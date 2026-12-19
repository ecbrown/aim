/*
 * aim_wfx_4c_partner.c -- which basins of a four-component run are the images of another, and whether their samples are
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 *
 * The flow integrates one basin per orbit of the certified group and hands the sink the images of its samples for every
 * other basin of the orbit (aim_flow_sink_buf_unfold_partner), in the order of the representative's samples within each
 * thread's bucket. The four-component BIE groups the samples of a basin by walking the buckets in order, so the k-th
 * sample of a partner is the image of the k-th sample of its representative. That is read off the flow's code, not
 * assumed: the plan checks every sample of every partner against the operation that is meant to produce it, and a
 * partner whose samples are not those images (the Becke partition emits its samples in its own order, a flow that used a
 * subgroup integrated the basin itself) is reported unverified and is computed as it always was.
 *
 * A basin is also refused as a partner, and computed on its own, when the orbit is not what the group says it is:
 * the populations of the two basins differ by more than the flow can account for, one is a nucleus and the other not, the
 * operation does not carry the nucleus of one onto the nucleus of the other, or the two nuclei differ in charge.
 */
#include "aim_4c_internal.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

/* index of the nucleus of a flow basin among all the centres of the state (ghost centres included), or -1 */
static int32_t partner_full_atom(const aim_wfx_4c_density *d, int32_t real_atom)
{
    if (real_atom < 0 || real_atom >= d->real_n_atoms) return -1;
    return d->real_atom_map ? d->real_atom_map[real_atom] : real_atom;
}

/* every sample of the partner is the image of the representative's sample of the same rank, with the same weight */
static int partner_points_match(const aim_sym_group *grp, const aim_sym_op *op, size_t n,
                                const double *rxyz, const double *rw, const double *pxyz, const double *pw)
{
    const double tol2 = 1e-9 * 1e-9; /* bohr: the images are computed with the same operation, to rounding */
    for (size_t k = 0u; k < n; ++k) {
        double img[3];
        aim_sym_apply_point(op, grp->com, rxyz + 3u * k, img);
        const double dx = img[0] - pxyz[3u * k + 0u];
        const double dy = img[1] - pxyz[3u * k + 1u];
        const double dz = img[2] - pxyz[3u * k + 2u];
        if (!(dx * dx + dy * dy + dz * dz <= tol2)) return 0;
        if (!(fabs(pw[k] - rw[k]) <= 1e-10 * fabs(rw[k]) + 1e-300)) return 0;
    }
    return 1;
}

AIM_INTERNAL void aim_4c_partner_plan_free(aim_4c_partner_plan *plan)
{
    if (!plan) return;
    free(plan->rep);
    free(plan->op);
    free(plan->verified);
    memset(plan, 0, sizeof(*plan));
}

AIM_INTERNAL int32_t aim_4c_partner_plan_build(
    const aim_wfx_4c_density *d,
    const aim_sym_group *grp,
    int32_t n_basins,
    const aim_basin_flow_result *basins,
    double pop_tol,
    const size_t *counts,
    const double *const *xyz,
    const double *const *wts,
    aim_4c_partner_plan *out)
{
    if (!out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    if (!d || n_basins < 0 || (n_basins > 0 && (!basins || !counts || !xyz || !wts))) return AIM_ERR_ARG;
    out->n_basins = n_basins;
    if (n_basins == 0) return AIM_OK;
    out->rep = (int32_t *)malloc((size_t)n_basins * sizeof(int32_t));
    out->op = (int32_t *)malloc((size_t)n_basins * sizeof(int32_t));
    out->verified = (uint8_t *)calloc((size_t)n_basins, sizeof(uint8_t));
    if (!out->rep || !out->op || !out->verified) {
        aim_4c_partner_plan_free(out);
        return AIM_ERR_NOMEM;
    }
    for (int32_t b = 0; b < n_basins; ++b) {
        out->rep[b] = b;
        out->op[b] = 0;
    }
    if (!grp || grp->n_ops <= 1 || n_basins < 2) return AIM_OK;

    double *ctr = (double *)calloc((size_t)n_basins * 3u, sizeof(double));
    if (!ctr) { aim_4c_partner_plan_free(out); return AIM_ERR_NOMEM; }
    for (int32_t b = 0; b < n_basins; ++b) memcpy(ctr + 3u * (size_t)b, basins[b].attractor_xyz, 3u * sizeof(double));
    aim_sym_orbits orb;
    memset(&orb, 0, sizeof(orb));
    int32_t rc = aim_sym_build_orbits(grp, n_basins, ctr, 0.0, &orb);
    if (rc != AIM_OK || orb.n_orbits >= n_basins) {
        aim_sym_orbits_free(&orb);
        free(ctr);
        if (rc != AIM_OK) { aim_4c_partner_plan_free(out); return rc; }
        return AIM_OK;
    }

    const double n_tol = fmax(1e-3, 4.0 * pop_tol);
    const double match = grp->site_tol > 0.0 ? grp->site_tol : (grp->geom_tol > 0.0 ? 10.0 * grp->geom_tol : 1e-5);
    for (int32_t b = 0; b < n_basins; ++b) {
        const int32_t r = orb.site_rep[b];
        if (r == b) continue;
        /* the guards: an orbit member that fails one is computed on its own, the rest of the orbit stays */
        int refuse = (r < 0 || r >= b);
        int32_t r_full = -1, b_full = -1;
        const aim_sym_op *op = NULL;
        if (!refuse) {
            const int32_t r_at = basins[r].atom_index, b_at = basins[b].atom_index;
            if ((r_at < 0) != (b_at < 0)) refuse = 1;
            else if (fabs(basins[r].N - basins[b].N) > n_tol) refuse = 1; /* the populations of two images agree */
            else if (orb.site_rep_op[b] < 0 || orb.site_rep_op[b] >= grp->n_ops) refuse = 1;
            else {
                op = &grp->ops[orb.site_rep_op[b]];
                if (r_at >= 0) {
                    r_full = partner_full_atom(d, r_at);
                    b_full = partner_full_atom(d, b_at);
                    if (r_full < 0 || b_full < 0 || !op->atom_perm || r_full >= grp->n_atoms || b_full >= grp->n_atoms ||
                        op->atom_perm[r_full] != b_full) {
                        refuse = 1;
                    } else if (!d->atomic_Z || fabs(d->atomic_Z[r_full] - d->atomic_Z[b_full]) > 1e-12) {
                        refuse = 1;
                    }
                }
            }
        }
        if (refuse) {
            ++out->n_refused;
            continue;
        }
        out->rep[b] = r;
        out->op[b] = orb.site_rep_op[b];
        ++out->n_partners;

        /* verification: the operation of the orbit, then any other that takes the attractor of r onto that of b (the
         * flow's own choice differs when the representative has a stabilizer); the first that reproduces every sample */
        if (counts[b] == 0u || counts[b] != counts[r] || !xyz[b] || !xyz[r] || !wts[b] || !wts[r]) continue;
        int32_t first = orb.site_rep_op[b];
        for (int32_t cand = -1; cand < grp->n_ops; ++cand) {
            const int32_t g = cand < 0 ? first : cand;
            if (cand >= 0 && g == first) continue;
            const aim_sym_op *cop = &grp->ops[g];
            if (cand >= 0) {
                double img[3];
                aim_sym_apply_point(cop, grp->com, ctr + 3u * (size_t)r, img);
                const double dx = img[0] - ctr[3u * (size_t)b + 0u];
                const double dy = img[1] - ctr[3u * (size_t)b + 1u];
                const double dz = img[2] - ctr[3u * (size_t)b + 2u];
                if (!(dx * dx + dy * dy + dz * dz <= match * match)) continue;
                if (r_full >= 0 && (!cop->atom_perm || cop->atom_perm[r_full] != b_full)) continue;
            }
            if (partner_points_match(grp, cop, counts[b], xyz[r], wts[r], xyz[b], wts[b])) {
                out->verified[b] = 1u;
                out->op[b] = g;
                ++out->n_verified;
                break;
            }
        }
    }
    aim_sym_orbits_free(&orb);
    free(ctr);
    return AIM_OK;
}

/* ---- the sentinel -------------------------------------------------------------------------------------------------- */

#define SENT_POINTS 6      /* points per (representative, operation) */
#define SENT_CANDIDATES 192
#define SENT_TERMS 6
#define SENT_TOL 1e-4      /* of the largest value of the term over the points: the BIE accepts its own closure at 8 x 1e-4 or more */

/* the two-electron terms at one point, with unit weight: the worker's sums over its threads */
static void sentinel_terms(aim_ctx *ctx, const aim_4c_bie_engine *eng, const double pt[3], double pop_tol,
                           int32_t n_threads, aim_4c_atom_bie *acc, double q[SENT_TERMS])
{
    static const double one = 1.0;
    aim_4c_bie_worker_ctx w;
    memset(&w, 0, sizeof(w));
    w.eng = eng;
    w.target_basin = -1;
    w.target_atom = -1;
    w.n_pts = 1;
    w.xyz = pt;
    w.wts = &one;
    w.pass_mode = 0;
    w.pop_tol = pop_tol;
    w.n_threads = n_threads;
    w.thread_acc = acc;
    memset(acc, 0, (size_t)n_threads * sizeof(*acc));
    aim_parallel_for(ctx, 1, aim_4c_bie_worker, &w);
    for (int k = 0; k < SENT_TERMS; ++k) q[k] = 0.0;
    for (int32_t t = 0; t < n_threads; ++t) {
        q[0] += acc[t].V_ee_coulomb_hartree;
        q[1] += acc[t].V_ee_coulomb_xc;
        q[2] += acc[t].V_ee_gaunt_hartree;
        q[3] += acc[t].V_ee_gaunt_xc;
        q[4] += acc[t].V_ee_breit_retard_hartree;
        q[5] += acc[t].V_ee_breit_retard_xc;
    }
}

AIM_INTERNAL int32_t aim_4c_partner_sentinel(
    aim_ctx *ctx,
    const aim_wfx_4c_density *d,
    const aim_4c_bie_engine *eng,
    const aim_sym_group *grp,
    const size_t *counts,
    const double *const *xyz,
    const double *const *wts,
    double pop_tol,
    int32_t n_threads,
    aim_4c_atom_bie *thread_acc,
    aim_4c_partner_plan *plan,
    double *worst_dev_out)
{
    if (worst_dev_out) *worst_dev_out = 0.0;
    if (!ctx || !d || !eng || !grp || !plan || !plan->rep || n_threads < 1 || !thread_acc) return 0;
    if (!(eng->need_coul || eng->need_gaunt || eng->need_breit)) return 0;
    const int32_t nb = plan->n_basins;
    int32_t n_refused_here = 0;
    uint8_t *done = (uint8_t *)calloc((size_t)nb, sizeof(uint8_t));
    if (!done) return 0; /* no sentinel, no refusal: the copy stands as it did */
    for (int32_t b = 0; b < nb; ++b) {
        const int32_t r = plan->rep[b];
        if (r == b || done[b] || counts[r] == 0u || !xyz[r] || !wts[r]) continue;
        const int32_t g = plan->op[b];
        if (g < 0 || g >= grp->n_ops) continue;
        /* the points of this representative that carry the most: the largest w rho among a stride through its samples */
        const size_t n = counts[r];
        const size_t n_cand = n < (size_t)SENT_CANDIDATES ? n : (size_t)SENT_CANDIDATES;
        size_t pick[SENT_POINTS];
        double score[SENT_POINTS];
        int n_pick = 0;
        for (size_t c = 0u; c < n_cand; ++c) {
            const size_t k = n_cand > 1u ? (c * (n - 1u)) / (n_cand - 1u) : 0u;
            double rho = 0.0;
            if (aim_wfx_4c_density_eval_point(d, xyz[r] + 3u * k, 0, &rho, NULL, NULL) != AIM_OK || !isfinite(rho)) continue;
            const double sc = fabs(wts[r][k]) * fabs(rho);
            if (!(sc > 0.0)) continue;
            int at = n_pick;
            if (n_pick < SENT_POINTS) ++n_pick;
            else if (sc <= score[SENT_POINTS - 1]) continue;
            else at = SENT_POINTS - 1;
            while (at > 0 && score[at - 1] < sc) { score[at] = score[at - 1]; pick[at] = pick[at - 1]; --at; }
            score[at] = sc;
            pick[at] = k;
        }
        double qa[SENT_POINTS][SENT_TERMS], qb[SENT_POINTS][SENT_TERMS];
        for (int j = 0; j < n_pick; ++j) {
            double img[3];
            sentinel_terms(ctx, eng, xyz[r] + 3u * pick[j], pop_tol, n_threads, thread_acc, qa[j]);
            aim_sym_apply_point(&grp->ops[g], grp->com, xyz[r] + 3u * pick[j], img);
            sentinel_terms(ctx, eng, img, pop_tol, n_threads, thread_acc, qb[j]);
        }
        double dev_pair = 0.0;
        for (int k = 0; k < SENT_TERMS; ++k) {
            double scale = 0.0, dmax = 0.0;
            for (int j = 0; j < n_pick; ++j) {
                if (fabs(qa[j][k]) > scale) scale = fabs(qa[j][k]);
                if (fabs(qb[j][k]) > scale) scale = fabs(qb[j][k]);
            }
            if (!(scale > 0.0)) continue;
            for (int j = 0; j < n_pick; ++j) {
                const double dd = fabs(qb[j][k] - qa[j][k]);
                if (!isfinite(dd)) { dmax = INFINITY; break; }
                if (dd > dmax) dmax = dd;
            }
            if (dmax / scale > dev_pair) dev_pair = dmax / scale;
        }
        if (worst_dev_out && dev_pair > *worst_dev_out) *worst_dev_out = dev_pair;
        /* every partner of this representative under this operation takes the verdict; the others are asked in turn */
        for (int32_t c = b; c < nb; ++c) {
            if (plan->rep[c] != r || plan->op[c] != g || done[c]) continue;
            done[c] = 1u;
            if (dev_pair <= SENT_TOL) continue;
            if (plan->verified[c]) --plan->n_verified;
            plan->verified[c] = 0u;
            plan->rep[c] = c;
            plan->op[c] = 0;
            --plan->n_partners;
            ++plan->n_refused;
            ++n_refused_here;
        }
    }
    free(done);
    return n_refused_here;
}
