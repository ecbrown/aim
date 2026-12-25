/*
 * aim_gasscf_magnetic.c — Static time-odd (magnetic) coupled-perturbed SA-GASSCF kernel
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_gasscf_magnetic.h"

#include <stdarg.h>

/* Algebra of CONVENTIONS.md, Section 9, Magnetic coupled-perturbed state-averaged GASSCF (the magnetic sibling of aim_gasscf_electric.c). The caller supplies the real
 * antisymmetric CI actions X_k c_i and Z^b c_i, the fixed-CI Hessian A and the mixed gradient g, and the resolvent of
 * every exact-spin sector; this file never sees a determinant. */

#define AIM_GAS_MAG_WEIGHT_TOL 1e-14
#define AIM_GAS_MAG_MAX_MEMBERS 16
#define AIM_GAS_MAG_RESIDUAL_TOL 1e-8

typedef struct aim_gas_mag_work {
    const aim_gas_mag_problem *p;
    double tol, soft, null_ratio;
    int32_t *cluster_n;       /* [n_states]            members of the multiplet of root i (including i) */
    int32_t *cluster;         /* [n_states][n_states]  their indices */
    int32_t *wset_n;          /* [n_states]            roots of the same sector and equal weight (including i) */
    int32_t *wset;            /* [n_states][n_states] */
    double ci_residual;
} aim_gas_mag_work;

static int32_t aim_gas_mag_fail(aim_gas_mag_report *rep, int32_t status, const char *name, const char *fmt, ...)
{
    va_list ap;
    char text[150];
    va_start(ap, fmt);
    vsnprintf(text, sizeof(text), fmt, ap);
    va_end(ap);
    snprintf(rep->detail, sizeof(rep->detail), "%.40s: %.150s", name, text);
    rep->status = status;
    aim_error_detail_set("%s", rep->detail);
    return status;
}

/* out = R_excl rhs for root i, the excluded roots being list[0..n_list), all ensemble roots of the sector of i */
static int32_t aim_gas_mag_apply(aim_gas_mag_work *w, size_t i, const int32_t *list, int32_t n_list, int32_t n_vec,
                                 const double *rhs, double *out)
{
    const aim_gas_mag_root *r = w->p->roots + i;
    const size_t nd = (size_t)r->n_det;
    double *excl = malloc((size_t)(n_list > 0 ? n_list : 1) * nd * sizeof(double));
    if (!excl) return AIM_ERR_NOMEM;
    for (int32_t m = 0; m < n_list; ++m) memcpy(excl + (size_t)m * nd, w->p->roots[list[m]].ci, nd * sizeof(double));
    double residual = 0.0;
    const aim_gas_mag_sector_ops *ops = w->p->sectors + r->sector;
    int32_t rc = ops->apply_R(ops->context, r->energy, n_list, excl, n_vec, rhs, out, &residual);
    free(excl);
    if (rc == AIM_OK && !isfinite(residual)) rc = AIM_ERR_PRECISION;
    if (rc == AIM_OK) w->ci_residual = fmax(w->ci_residual, residual);
    return rc;
}

void aim_gas_mag_result_destroy(aim_gas_mag_result *r)
{
    if (!r) return;
    free(r->S); free(r->delta); free(r->delta_offset); free(r->gamma1); free(r->gamma1_sa);
    free(r->multiplet_of); free(r->multiplets);
    memset(r, 0, sizeof(*r));
}

static double aim_gas_mag_dot(size_t n, const double *a, const double *b)
{
    double v = 0.0;
    for (size_t j = 0; j < n; ++j) v += a[j] * b[j];
    return v;
}

int32_t aim_gas_cp_magnetic(const aim_gas_mag_problem *p, aim_gas_mag_result *res, aim_gas_mag_report *rep)
{
    if (!rep) return AIM_ERR_ARG;
    *rep = (aim_gas_mag_report){.status = AIM_ERR_ARG, .min_unequal_weight_gap = NAN, .outside_min_gap = NAN};
    if (res) memset(res, 0, sizeof(*res));
    if (!p || !res || !p->roots || !p->sectors || p->n_states < 1 || p->n_sector < 1 || p->n_active < 1 ||
        (p->n_pair > 0 && (!p->A || !p->g))) {
        snprintf(rep->detail, sizeof(rep->detail), "mag_argument: missing input");
        return AIM_ERR_ARG;
    }
    const size_t ns = p->n_states, np = p->n_pair, nf = AIM_GAS_MAG_FIELDS;
    if (ns > 4096 || np > 8192) return aim_gas_mag_fail(rep, AIM_ERR_RANGE, "mag_size", "n_states %zu n_pair %zu", ns, np);
    rep->n_pair = (int32_t)np;
    aim_gas_mag_work w;
    memset(&w, 0, sizeof(w));
    w.p = p;
    w.tol = p->degeneracy_tolerance > 0.0 ? p->degeneracy_tolerance : 1e-8;
    w.soft = p->soft_gap > 0.0 ? p->soft_gap : 1e-4;
    w.null_ratio = p->null_ratio > 0.0 ? p->null_ratio : 1e-8;
    const size_t na2 = (size_t)p->n_active * (size_t)p->n_active;
    size_t total_delta = 0;
    double weights = 0.0;
    for (size_t i = 0; i < ns; ++i) {
        const aim_gas_mag_root *r = p->roots + i;
        if (r->n_det < 1 || r->sector < 0 || (size_t)r->sector >= p->n_sector || !r->ci || !r->Z ||
            (np > 0 && !r->X) || !r->transition || !isfinite(r->energy) || !(r->weight >= 0.0 && r->weight <= 1.0))
            return aim_gas_mag_fail(rep, AIM_ERR_UNSUPPORTED, "mag_root", "root %zu is incomplete", i);
        weights += r->weight;
        total_delta += nf * (size_t)r->n_det;
    }
    if (fabs(weights - 1.0) > 1e-10)
        return aim_gas_mag_fail(rep, AIM_ERR_PRECISION, "mag_weights", "weights sum to %.15g", weights);

    int32_t rc = AIM_ERR_NOMEM;
    const size_t npa = np > 0 ? np : 1;
    w.cluster_n = calloc(ns, sizeof(int32_t));
    w.cluster = calloc(ns * ns, sizeof(int32_t));
    w.wset_n = calloc(ns, sizeof(int32_t));
    w.wset = calloc(ns * ns, sizeof(int32_t));
    res->n_states = ns; res->n_pair = np; res->n_active = p->n_active;
    res->S = calloc(nf * npa, sizeof(double));
    res->delta = calloc(total_delta, sizeof(double));
    res->delta_offset = calloc(ns, sizeof(size_t));
    res->gamma1 = calloc(ns * nf * na2, sizeof(double));
    res->gamma1_sa = calloc(nf * na2, sizeof(double));
    res->multiplet_of = malloc(ns * sizeof(int32_t));
    res->multiplets = calloc(ns, sizeof(aim_gas_mag_multiplet));
    double *delta_sa = calloc(total_delta, sizeof(double));
    double *Smat = calloc(npa * npa, sizeof(double));
    double *eval = malloc(npa * sizeof(double));
    double *evec = malloc(npa * npa * sizeof(double));
    double *rhs = calloc(nf * npa, sizeof(double));
    double *tmp = malloc(npa * npa * sizeof(double));
    double op_scale = 0.0;
    if (!w.cluster_n || !w.cluster || !w.wset_n || !w.wset || !res->S || !res->delta || !res->delta_offset ||
        !res->gamma1 || !res->gamma1_sa || !res->multiplet_of || !res->multiplets || !delta_sa || !Smat || !eval ||
        !evec || !rhs || !tmp) goto done;
    for (size_t i = 0; i < ns; ++i) res->multiplet_of[i] = -1;
    {
        size_t off = 0;
        for (size_t i = 0; i < ns; ++i) {
            res->delta_offset[i] = off;
            off += nf * (size_t)p->roots[i].n_det;
        }
    }

    /* ---- multiplets (transitive single-linkage partition), equal-weight sets, refusals, small-gap diagnostics ---- */
    for (size_t i = 0; i < ns; ++i) {
        const aim_gas_mag_root *ri = p->roots + i;
        for (size_t j = 0; j < ns; ++j) {
            const aim_gas_mag_root *rj = p->roots + j;
            if (rj->sector != ri->sector) continue;
            if (rj->n_det != ri->n_det) {
                rc = aim_gas_mag_fail(rep, AIM_ERR_ARG, "mag_root", "sector size mismatch between roots %zu and %zu", i, j);
                goto done;
            }
            const double dot = aim_gas_mag_dot((size_t)ri->n_det, ri->ci, rj->ci);
            if (fabs(dot - (i == j ? 1.0 : 0.0)) > 1e-8) {
                rc = aim_gas_mag_fail(rep, AIM_ERR_PRECISION, "mag_roots_not_orthonormal", "<c_%zu|c_%zu> = %.3e", i, j, dot);
                goto done;
            }
            if (fabs(rj->weight - ri->weight) <= AIM_GAS_MAG_WEIGHT_TOL) w.wset[i * ns + (size_t)w.wset_n[i]++] = (int32_t)j;
        }
    }
    /* Connected components of |E_i - E_j| <= tol inside each sector partition overlapping chains consistently. */
    {
        unsigned char *seen = calloc(ns, sizeof(unsigned char));
        int32_t *queue = malloc(ns * sizeof(int32_t));
        if (!seen || !queue) { free(seen); free(queue); rc = AIM_ERR_NOMEM; goto done; }
        for (size_t i = 0; i < ns; ++i) {
            if (seen[i]) continue;
            int32_t head = 0, tail = 0;
            seen[i] = 1;
            queue[tail++] = (int32_t)i;
            while (head < tail) {
                const int32_t cur = queue[head++];
                for (size_t j = 0; j < ns; ++j) {
                    if (seen[j] || p->roots[j].sector != p->roots[cur].sector) continue;
                    if (fabs(p->roots[j].energy - p->roots[cur].energy) <= w.tol) {
                        seen[j] = 1;
                        queue[tail++] = (int32_t)j;
                    }
                }
            }
            if (tail > AIM_GAS_MAG_MAX_MEMBERS) {
                free(seen); free(queue);
                rc = aim_gas_mag_fail(rep, AIM_ERR_UNSUPPORTED, "mag_multiplet_size", "more than %d members", AIM_GAS_MAG_MAX_MEMBERS);
                goto done;
            }
            /* Sort component indices ascending for deterministic multiplet member ordering. */
            for (int32_t a = 0; a < tail; ++a)
                for (int32_t b = a + 1; b < tail; ++b)
                    if (queue[b] < queue[a]) { const int32_t t = queue[a]; queue[a] = queue[b]; queue[b] = t; }
            for (int32_t a = 0; a < tail; ++a) {
                const size_t ri_idx = (size_t)queue[a];
                w.cluster_n[ri_idx] = tail;
                memcpy(w.cluster + ri_idx * ns, queue, (size_t)tail * sizeof(int32_t));
            }
        }
        free(seen); free(queue);
    }
    for (size_t i = 0; i < ns; ++i) {
        const aim_gas_mag_root *ri = p->roots + i;
        int32_t count = 0;
        const aim_gas_mag_sector_ops *ops = p->sectors + ri->sector;
        rc = ops->count_near(ops->context, ri->energy, w.tol, &count);
        if (rc != AIM_OK) goto done;
        if (count > w.cluster_n[i]) {
            rc = aim_gas_mag_fail(rep, AIM_ERR_PRECISION, "degenerate_partner_outside_ensemble",
                                  "root %zu (E = %.12f) has %d degenerate states in its sector, %d in the ensemble",
                                  i, ri->energy, (int)count, (int)w.cluster_n[i]);
            goto done;
        }
        if (ops->min_outside_gap) {
            double ens_E[64];
            int32_t n_ens = 0;
            for (size_t j = 0; j < ns && n_ens < 64; ++j)
                if (p->roots[j].sector == ri->sector) ens_E[n_ens++] = p->roots[j].energy;
            double og = NAN;
            if (n_ens < 64 && ops->min_outside_gap(ops->context, ri->energy, w.tol, w.soft, n_ens, ens_E, &og) == AIM_OK &&
                isfinite(og) && og > w.tol && og < w.soft) {
                rep->diagnostics |= AIM_GAS_MAG_DIAG_SMALL_GAP_OUTSIDE;
                if (!(og >= rep->outside_min_gap)) rep->outside_min_gap = og;
            }
        } else {
            int32_t soft_count = 0, soft_ens = 0;
            for (size_t j = 0; j < ns; ++j)
                if (p->roots[j].sector == ri->sector && fabs(p->roots[j].energy - ri->energy) <= w.soft) ++soft_ens;
            if (ops->count_near(ops->context, ri->energy, w.soft, &soft_count) == AIM_OK && soft_count > soft_ens)
                rep->diagnostics |= AIM_GAS_MAG_DIAG_SMALL_GAP_OUTSIDE;
        }
        for (int32_t m = 0; m < w.cluster_n[i]; ++m) {
            const aim_gas_mag_root *rm = p->roots + w.cluster[i * ns + (size_t)m];
            if (fabs(rm->weight - ri->weight) > AIM_GAS_MAG_WEIGHT_TOL) {
                rc = aim_gas_mag_fail(rep, AIM_ERR_PRECISION, "degenerate_cluster_unequal_weights",
                                      "roots %zu and %d are degenerate within %.1e with weights %.12g and %.12g",
                                      i, (int)w.cluster[i * ns + (size_t)m], w.tol, ri->weight, rm->weight);
                goto done;
            }
        }
    }
    for (size_t i = 0; i < ns; ++i) for (size_t j = i + 1; j < ns; ++j) {
        const aim_gas_mag_root *ri = p->roots + i, *rj = p->roots + j;
        if (ri->sector != rj->sector) continue;
        const double gap = fabs(ri->energy - rj->energy), dw = fabs(ri->weight - rj->weight);
        if (gap > w.tol && gap < w.soft && dw > AIM_GAS_MAG_WEIGHT_TOL) {
            rep->diagnostics |= AIM_GAS_MAG_DIAG_SMALL_GAP_UNEQUAL;
            if (!(gap >= rep->min_unequal_weight_gap)) {
                rep->min_unequal_weight_gap = gap;
                rep->min_weight_difference_at_gap = dw;
            }
        }
    }

    /* ---- Schur complement and right-hand sides, with the SA resolvent R^SA (equal-weight roots removed) -------- */
    if (np > 0) {
        for (size_t k = 0; k < np; ++k) for (size_t l = 0; l < np; ++l)
            Smat[k * np + l] = 0.5 * (p->A[k * np + l] + p->A[l * np + k]);
        double asym = 0.0, scale = 0.0;
        for (size_t k = 0; k < np; ++k) for (size_t l = 0; l < np; ++l) {
            asym = fmax(asym, fabs(p->A[k * np + l] - p->A[l * np + k]));
            scale = fmax(scale, fabs(p->A[k * np + l]));
        }
        op_scale = scale;
        if (!(asym <= 1e-6 * (1.0 + scale))) {
            rc = aim_gas_mag_fail(rep, AIM_ERR_PRECISION, "mag_hessian_asymmetric", "|A - A^T| = %.3e (largest element %.3e)", asym, scale);
            goto done;
        }
        for (size_t b = 0; b < nf; ++b) for (size_t k = 0; k < np; ++k) rhs[b * np + k] = -p->g[b * np + k];
        for (size_t i = 0; i < ns; ++i) {
            const aim_gas_mag_root *ri = p->roots + i;
            if (ri->weight == 0.0) continue;
            const size_t nd = (size_t)ri->n_det;
            double *Y = malloc((np + nf) * nd * sizeof(double));
            double *M = malloc(np * nf * sizeof(double));
            if (!Y || !M) { free(Y); free(M); rc = AIM_ERR_NOMEM; goto done; }
            double *Yz = Y + np * nd;
            rc = aim_gas_mag_apply(&w, i, w.wset + i * ns, w.wset_n[i], (int32_t)np, ri->X, Y);
            if (rc == AIM_OK) rc = aim_gas_mag_apply(&w, i, w.wset + i * ns, w.wset_n[i], (int32_t)nf, ri->Z, Yz);
            if (rc == AIM_OK) rc = aim_dgemm(0, 1, (int32_t)np, (int32_t)np, (int32_t)nd, 1.0, ri->X, Y, 0.0, tmp);
            if (rc == AIM_OK) {
                double tmax = 0.0;
                for (size_t k = 0; k < np * np; ++k) { tmax = fmax(tmax, fabs(tmp[k])); Smat[k] -= 2.0 * ri->weight * tmp[k]; }
                op_scale += 2.0 * ri->weight * tmax;
            }
            if (rc == AIM_OK) rc = aim_dgemm(0, 1, (int32_t)np, (int32_t)nf, (int32_t)nd, 2.0 * ri->weight, ri->X, Yz, 0.0, M);
            if (rc == AIM_OK) for (size_t k = 0; k < np; ++k) for (size_t b = 0; b < nf; ++b) rhs[b * np + k] += M[k * nf + b];
            free(Y); free(M);
            if (rc != AIM_OK) goto done;
        }
        for (size_t k = 0; k < np; ++k) for (size_t l = k + 1; l < np; ++l) {
            const double s = 0.5 * (Smat[k * np + l] + Smat[l * np + k]);
            Smat[k * np + l] = Smat[l * np + k] = s;
        }
        rc = aim_dsyev((int32_t)np, Smat, eval, evec);
        if (rc != AIM_OK) goto done;
        double emax = 0.0, emin = INFINITY;
        size_t imin = 0;
        for (size_t k = 0; k < np; ++k) {
            const double a = fabs(eval[k]);
            emax = fmax(emax, a);
            if (a < emin) { emin = a; imin = k; }
            if (eval[k] < 0.0) ++rep->negative_curvatures;
        }
        rep->minimum_abs_curvature = emin;
        rep->maximum_abs_curvature = emax;
        rep->minimum_curvature = eval[0];
        if (rep->negative_curvatures) rep->diagnostics |= AIM_GAS_MAG_DIAG_NEGATIVE_CURVATURE;
        if (!(emax > 0.0) || !(emin > w.null_ratio * emax) || !(emin > 128.0 * DBL_EPSILON * op_scale)) {
            size_t dom = 0;
            for (size_t k = 1; k < np; ++k) if (fabs(evec[k * np + imin]) > fabs(evec[dom * np + imin])) dom = k;
            rc = aim_gas_mag_fail(rep, AIM_ERR_PRECISION, "mag_null_orbital_mode",
                                  "smallest |curvature| %.3e, largest %.3e, operand scale %.3e (pair %zu dominates)", emin, emax, op_scale, dom);
            goto done;
        }
        /* S^b = V diag(1/ev) V^T rhs_b */
        for (size_t b = 0; b < nf; ++b) {
            for (size_t m = 0; m < np; ++m) {
                double c = 0.0;
                for (size_t k = 0; k < np; ++k) c += evec[k * np + m] * rhs[b * np + k];
                tmp[m] = c / eval[m];
            }
            for (size_t k = 0; k < np; ++k) {
                double v = 0.0;
                for (size_t m = 0; m < np; ++m) v += evec[k * np + m] * tmp[m];
                res->S[b * np + k] = v;
            }
            double defect = 0.0, rmax = 0.0;
            for (size_t k = 0; k < np; ++k) {
                double v = -rhs[b * np + k];
                for (size_t l = 0; l < np; ++l) v += Smat[k * np + l] * res->S[b * np + l];
                defect = fmax(defect, fabs(v));
                rmax = fmax(rmax, fabs(rhs[b * np + k]));
            }
            if (!(defect <= AIM_GAS_MAG_RESIDUAL_TOL * (rmax > 0.0 ? rmax : 1.0))) {
                rc = aim_gas_mag_fail(rep, AIM_ERR_PRECISION, "mag_schur_residual", "|S x - b| = %.3e (|b| = %.3e)", defect, rmax);
                goto done;
            }
        }
    }

    /* ---- CI response of every root (the multiplet removed) and of the SA sums (equal-weight roots removed) ----- */
    for (size_t i = 0; i < ns; ++i) {
        const aim_gas_mag_root *ri = p->roots + i;
        const size_t nd = (size_t)ri->n_det;
        double *vec = malloc(nf * nd * sizeof(double));
        if (!vec) { rc = AIM_ERR_NOMEM; goto done; }
        for (size_t b = 0; b < nf; ++b) memcpy(vec + b * nd, ri->Z + b * nd, nd * sizeof(double));
        if (np > 0) rc = aim_dgemm(0, 0, (int32_t)nf, (int32_t)nd, (int32_t)np, 1.0, res->S, ri->X, 1.0, vec);
        else rc = AIM_OK;
        double *delta = res->delta + res->delta_offset[i];
        if (rc == AIM_OK) rc = aim_gas_mag_apply(&w, i, w.cluster + i * ns, w.cluster_n[i], (int32_t)nf, vec, delta);
        if (rc == AIM_OK) for (size_t d = 0; d < nf * nd; ++d) delta[d] = -delta[d];
        double *dsa = delta_sa + res->delta_offset[i];
        if (rc == AIM_OK) {
            if (ri->weight > 0.0 && w.wset_n[i] != w.cluster_n[i]) {
                rc = aim_gas_mag_apply(&w, i, w.wset + i * ns, w.wset_n[i], (int32_t)nf, vec, dsa);
                if (rc == AIM_OK) for (size_t d = 0; d < nf * nd; ++d) dsa[d] = -dsa[d];
            } else memcpy(dsa, delta, nf * nd * sizeof(double));
        }
        free(vec);
        if (rc != AIM_OK) goto done;
    }
    rep->max_ci_residual = w.ci_residual;

    /* ---- first-order active 1-RDM, per root and state-averaged ------------------------------------------------- */
    {
        double *g1 = malloc(na2 * sizeof(double));
        if (!g1) { rc = AIM_ERR_NOMEM; goto done; }
        for (size_t i = 0; i < ns; ++i) {
            const aim_gas_mag_root *ri = p->roots + i;
            const size_t nd = (size_t)ri->n_det;
            for (size_t b = 0; b < nf; ++b) {
                rc = ri->transition(ri->transition_context, ri->ci, res->delta + res->delta_offset[i] + b * nd,
                                    res->gamma1 + (i * nf + b) * na2);
                if (rc != AIM_OK) break;
                if (ri->weight > 0.0) {
                    rc = ri->transition(ri->transition_context, ri->ci, delta_sa + res->delta_offset[i] + b * nd, g1);
                    if (rc != AIM_OK) break;
                    for (size_t t = 0; t < na2; ++t) res->gamma1_sa[b * na2 + t] += ri->weight * g1[t];
                }
            }
            if (rc != AIM_OK) break;
        }
        free(g1);
        if (rc != AIM_OK) goto done;
    }

    /* ---- orbital equation residual, multiplets and their Zeeman matrices, quasi-degenerate diagnostic ----------- */
    {
        double res_max = 0.0;
        for (size_t b = 0; b < nf && np > 0; ++b) for (size_t k = 0; k < np; ++k) {
            double v = p->g[b * np + k];
            for (size_t l = 0; l < np; ++l) v += p->A[k * np + l] * res->S[b * np + l];
            for (size_t i = 0; i < ns; ++i) {
                const aim_gas_mag_root *ri = p->roots + i;
                if (ri->weight == 0.0) continue;
                const size_t nd = (size_t)ri->n_det;
                v += 2.0 * ri->weight * aim_gas_mag_dot(nd, ri->X + k * nd, delta_sa + res->delta_offset[i] + b * nd);
            }
            res_max = fmax(res_max, fabs(v));
        }
        rep->max_equation_residual = res_max;
        for (size_t i = 0; i < ns; ++i) {
            if (w.cluster_n[i] < 2 || res->multiplet_of[i] >= 0) continue;
            int32_t lowest = 1;
            for (int32_t m = 0; m < w.cluster_n[i]; ++m) if ((size_t)w.cluster[i * ns + (size_t)m] < i) lowest = 0;
            if (!lowest) continue;
            aim_gas_mag_multiplet *mp = res->multiplets + res->n_multiplets;
            mp->sector = p->roots[i].sector;
            mp->n_members = w.cluster_n[i];
            mp->weight = p->roots[i].weight;
            for (int32_t m = 0; m < mp->n_members; ++m) {
                mp->members[m] = w.cluster[i * ns + (size_t)m];
                res->multiplet_of[mp->members[m]] = (int32_t)res->n_multiplets;
            }
            ++res->n_multiplets;
        }
        rep->n_multiplets = (int32_t)res->n_multiplets;
        for (size_t mi = 0; mi < res->n_multiplets; ++mi) {
            aim_gas_mag_multiplet *mp = res->multiplets + mi;
            for (size_t b = 0; b < nf; ++b) for (int32_t q = 0; q < mp->n_members; ++q) {
                const aim_gas_mag_root *rq = p->roots + mp->members[q];
                const size_t nd = (size_t)rq->n_det;
                double *uq = malloc(nd * sizeof(double));
                if (!uq) { rc = AIM_ERR_NOMEM; goto done; }
                memcpy(uq, rq->Z + b * nd, nd * sizeof(double));
                for (size_t k = 0; k < np; ++k) {
                    const double s = res->S[b * np + k];
                    for (size_t d = 0; d < nd; ++d) uq[d] += s * rq->X[k * nd + d];
                }
                for (int32_t pm = 0; pm < mp->n_members; ++pm)
                    mp->zeeman[b][(size_t)pm * AIM_GAS_MAG_MAX_MEMBERS + (size_t)q] =
                        aim_gas_mag_dot(nd, p->roots[mp->members[pm]].ci, uq);
                free(uq);
            }
            for (size_t b = 0; b < nf; ++b) {
                double norm2 = 0.0;
                for (int32_t pm = 0; pm < mp->n_members; ++pm)
                    for (int32_t q = 0; q < mp->n_members; ++q) {
                        const double z = mp->zeeman[b][(size_t)pm * AIM_GAS_MAG_MAX_MEMBERS + (size_t)q];
                        norm2 += z * z;
                    }
                rep->max_multiplet_zeeman_norm = fmax(rep->max_multiplet_zeeman_norm, sqrt(norm2));
            }
        }
        double ratio = 0.0;
        for (size_t i = 0; i < ns; ++i) for (size_t j = i + 1; j < ns; ++j) {
            const aim_gas_mag_root *ri = p->roots + i, *rj = p->roots + j;
            if (ri->sector != rj->sector) continue;
            const double gap = fabs(ri->energy - rj->energy);
            if (!(gap > w.tol && gap < w.soft)) continue;
            const size_t nd = (size_t)rj->n_det;
            double mmax = 0.0;
            for (size_t b = 0; b < nf; ++b) {
                double v = aim_gas_mag_dot(nd, ri->ci, rj->Z + b * nd);
                for (size_t k = 0; k < np; ++k) v += res->S[b * np + k] * aim_gas_mag_dot(nd, ri->ci, rj->X + k * nd);
                mmax = fmax(mmax, fabs(v));
            }
            ratio = fmax(ratio, mmax / gap);
        }
        rep->quasi_degenerate_ratio = ratio;
        if (ratio > 1e-6) rep->diagnostics |= AIM_GAS_MAG_DIAG_QUASI_DEGENERATE;
    }
    rc = AIM_OK;
done:
    free(delta_sa); free(Smat); free(eval); free(evec); free(rhs); free(tmp);
    free(w.cluster_n); free(w.cluster); free(w.wset_n); free(w.wset);
    if (rc != AIM_OK) {
        aim_gas_mag_result_destroy(res);
        if (rep->status == AIM_ERR_ARG || rep->detail[0] == '\0') {
            /* a refusal that a callback named (the resolvent's) is kept as it was said */
            const char *cause = aim_last_error_detail();
            if (cause && cause[0]) snprintf(rep->detail, sizeof(rep->detail), "%.150s (status %d)", cause, (int)rc);
            else snprintf(rep->detail, sizeof(rep->detail), "mag_kernel: status %d", (int)rc);
        }
    }
    rep->status = rc;
    return rc;
}
