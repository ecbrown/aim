/*
 * aim_response_si.c — State Interaction <Psi_0|Op|Psi_1> & Flux-Corrected GIAO
 *                     Magnetic Susceptibility / NMR Shielding Basin Closure
 *
 * Implements exact origin-covariant and translation-invariant real-space partitioning:
 *   1) <Psi_0|Op|Psi_1> electric (length & velocity) and magnetic transition moments
 *      across steepest-ascent basins of the positive state-averaged selector
 *      0.5 * (rho_0 + rho_1), decomposing intra-basin polarization and inter-basin CT flux.
 *   2) Translation-covariant GIAO induced first-order current density J_{alpha,beta}(r),
 *      with the London overlap, Hamiltonian, and exchange derivatives and the coupled
 *      orbital response. Molecular moments use independent analytic AO integrals.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"
#include "aim/observables.h"

#include <math.h>
#include <stdarg.h>
#include <stdlib.h>
#include <string.h>

#define AIM_RSP_PPM 1e6

/* A mode of the orbital-rotation Hessian that the data cannot tell from a null mode. The Hessian of a converged determinant
 * is known to the accuracy of its density, so the exact null mode of a family of determinants that rotate into one another
 * (the symmetry-broken ground state of a linear molecule, which is what OH- is in the compact basis: sigma^8 pi^2, 1.09 Ha
 * below the cylindrical state) is computed at 1e-12 to 4e-12 of the largest eigenvalue with either sign (OH-, seven bond
 * lengths: -3.3e-10, -5.3e-10, -1.3e-11, +1.7e-10, +3.1e-10, +4.1e-10, +2.0e-10 Ha against 224), and the threshold of 1e-12
 * that stood here lay inside that noise and was decided by it. A mode at or below AIM_RSP_NULL_MODE_RATIO of the largest
 * eigenvalue is refused, in the electric and in the magnetic response alike (HCO+ in the compact basis, a symmetry-broken
 * state too, has its null mode at +5.8e-8 Ha, 2.6e-10 of the largest). The least curvature of a closed-shell determinant
 * that is a minimum is far above it (OH-: the mode next to the null one is 1.5e-3 to 2.2e-3 of the largest). */
#define AIM_RSP_NULL_MODE_RATIO 1e-8

typedef struct aim_rsp_null_mode {
    int32_t occupied;   /* -1 when no mode was refused */
    int32_t virt;
    double  eigenvalue;
    double  ratio;
} aim_rsp_null_mode;

typedef struct aim_rsp_grid {
    int32_t  n_atoms;
    int32_t  n_radial;
    int32_t  n_angular;
    aim_int  n_per_center;
    aim_int  n_pts;
    double  *pts_xyz;
    double  *pts_w;
    double  *pts_raw_w;
    double  *pts_offset_xyz;
    int32_t *pts_owner;
} aim_rsp_grid;

static double aim_rsp_becke_weight(
    int32_t nat, const double *atom_xyz, int32_t target, const double r[3])
{
    if (nat <= 1) return 1.0;
    double *dist = (double *)malloc((size_t)nat * sizeof(double));
    double *P = (double *)malloc((size_t)nat * sizeof(double));
    if (!dist || !P) {
        free(dist);
        free(P);
        return NAN;
    }
    for (int32_t i = 0; i < nat; ++i) {
        double dx = r[0] - atom_xyz[3 * i + 0];
        double dy = r[1] - atom_xyz[3 * i + 1];
        double dz = r[2] - atom_xyz[3 * i + 2];
        dist[i] = sqrt(dx * dx + dy * dy + dz * dz);
    }
    double sumP = 0.0;
    for (int32_t i = 0; i < nat; ++i) {
        double prod = 1.0;
        for (int32_t j = 0; j < nat; ++j) {
            if (i == j) continue;
            double dx = atom_xyz[3 * i + 0] - atom_xyz[3 * j + 0];
            double dy = atom_xyz[3 * i + 1] - atom_xyz[3 * j + 1];
            double dz = atom_xyz[3 * i + 2] - atom_xyz[3 * j + 2];
            double Rij = sqrt(dx * dx + dy * dy + dz * dz);
            double mu = (Rij > 1e-12) ? ((dist[i] - dist[j]) / Rij) : 0.0;
            for (int it = 0; it < 3; ++it) {
                mu = 1.5 * mu - 0.5 * mu * mu * mu;
            }
            prod *= 0.5 * (1.0 - mu);
        }
        P[i] = prod;
        sumP += prod;
    }
    double out = (sumP > 1e-30) ? (P[target] / sumP) : ((target == 0) ? 1.0 : 0.0);
    free(dist);
    free(P);
    return out;
}

typedef struct aim_rsp_avg_field_ctx {
    const aim_wfn *w0;
    const aim_wfn *w1;
} aim_rsp_avg_field_ctx;

static void aim_rsp_avg_log_density(
    const void *user, const double x[3], double *scr, double *ln_rho, double g[3])
{
    const aim_rsp_avg_field_ctx *fc = (const aim_rsp_avg_field_ctx *)user;
    double j0[10] = {0.0}, j1[10] = {0.0};
    aim_eval_density_point_buf(fc->w0, x, 1, scr, j0, j0 + 1, NULL, NULL, NULL, NULL);
    if (fc->w1 && fc->w1 != fc->w0) {
        aim_eval_density_point_buf(fc->w1, x, 1, scr, j1, j1 + 1, NULL, NULL, NULL, NULL);
    } else {
        memcpy(j1, j0, sizeof(j0));
    }
    double r = 0.5 * (j0[0] + j1[0]);
    if (r > 1e-300) {
        *ln_rho = log(r);
        g[0] = 0.5 * (j0[1] + j1[1]) / r;
        g[1] = 0.5 * (j0[2] + j1[2]) / r;
        g[2] = 0.5 * (j0[3] + j1[3]) / r;
    } else {
        *ln_rho = -690.0;
        g[0] = g[1] = g[2] = 0.0;
    }
}

static int32_t aim_rsp_avg_log_hessian(const void *user, const double x[3], double *scr, double H[9])
{
    const aim_rsp_avg_field_ctx *fc = (const aim_rsp_avg_field_ctx *)user;
    double rho0 = 0.0, rho1 = 0.0, g0[3], g1[3], h0[9], h1[9];
    aim_eval_density_point_buf(fc->w0, x, 2, scr, &rho0, g0, h0, NULL, NULL, NULL);
    if (fc->w1 && fc->w1 != fc->w0) {
        aim_eval_density_point_buf(fc->w1, x, 2, scr, &rho1, g1, h1, NULL, NULL, NULL);
    } else {
        rho1 = rho0;
        memcpy(g1, g0, sizeof(g0));
        memcpy(h1, h0, sizeof(h0));
    }
    const double rho = 0.5 * (rho0 + rho1);
    if (!(rho > 1e-300) || !isfinite(rho)) return AIM_ERR_RANGE;
    for (int i = 0; i < 3; ++i) {
        const double g = 0.5 * (g0[i] + g1[i]) / rho;
        for (int j = 0; j < 3; ++j) {
            const double grad_j = 0.5 * (g0[j] + g1[j]);
            H[3 * i + j] = 0.5 * (h0[3 * i + j] + h1[3 * i + j]) / rho - g * (grad_j / rho);
        }
    }
    return aim_all_finite(H, 9) ? AIM_OK : AIM_ERR_RANGE;
}

static double aim_rsp_avg_density(
    const void *user, const double x[3], double *scr)
{
    const aim_rsp_avg_field_ctx *fc = (const aim_rsp_avg_field_ctx *)user;
    double j0[10] = {0.0}, j1[10] = {0.0};
    aim_eval_density_point_buf(fc->w0, x, 0, scr, j0, NULL, NULL, NULL, NULL, NULL);
    if (fc->w1 && fc->w1 != fc->w0) {
        aim_eval_density_point_buf(fc->w1, x, 0, scr, j1, NULL, NULL, NULL, NULL, NULL);
    } else {
        j1[0] = j0[0];
    }
    return 0.5 * (j0[0] + j1[0]);
}

static int32_t *aim_rsp_build_site_perm(const aim_sym_group *grp, int32_t n_sites, const double *site_xyz)
{
    if (!grp || grp->n_ops <= 0 || n_sites <= 0 || !site_xyz) return NULL;
    int32_t *perm = (int32_t *)malloc((size_t)grp->n_ops * (size_t)n_sites * sizeof(int32_t));
    int32_t *used = (int32_t *)calloc((size_t)n_sites, sizeof(int32_t));
    if (!perm || !used) {
        free(perm); free(used);
        return NULL;
    }
    /* the sites are matched at the tolerance of the run's symmetry state (aim_sym_tolerances) */
    const double tol = (grp->site_tol > 0.0) ? grp->site_tol : ((grp->geom_tol > 0.0) ? 10.0 * grp->geom_tol : 1e-5);
    const double tol2 = tol * tol;
    for (int32_t g = 0; g < grp->n_ops; ++g) {
        memset(used, 0, (size_t)n_sites * sizeof(int32_t));
        const aim_sym_op *op = &grp->ops[g];
        for (int32_t b = 0; b < n_sites; ++b) {
            double r[3];
            aim_sym_apply_point(op, grp->com, site_xyz + 3 * b, r);
            int32_t best = -1;
            double best_d2 = tol2;
            for (int32_t c = 0; c < n_sites; ++c) {
                double dx = r[0] - site_xyz[3 * c + 0];
                double dy = r[1] - site_xyz[3 * c + 1];
                double dz = r[2] - site_xyz[3 * c + 2];
                double d2 = dx * dx + dy * dy + dz * dz;
                if (d2 <= best_d2) { best_d2 = d2; best = c; }
            }
            if (best < 0 || used[best]) {
                free(perm); free(used);
                return NULL;
            }
            used[best] = 1;
            perm[(size_t)g * (size_t)n_sites + (size_t)b] = best;
        }
    }
    free(used);
    return perm;
}

typedef struct aim_rsp_grid_job {
    int32_t               nat;
    const double         *at_xyz;
    int32_t               n_r;
    int32_t               n_ang;
    const double         *rad_r;
    const double         *rad_w;
    const double         *ang_dir3;
    const double         *ang_w;
    aim_basin_field      *bf;
    double               *pts_xyz;
    double               *pts_w;
    double               *pts_raw_w;
    double               *pts_offset_xyz;
    int32_t              *pts_owner;
    const aim_sym_orbits *sym_orb;
} aim_rsp_grid_job;

static void aim_rsp_grid_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    aim_rsp_grid_job *jb = (aim_rsp_grid_job *)arg;
    double *scr = (double *)malloc((size_t)jb->bf->n_scratch * sizeof(double));
    const int32_t n_per_atom = jb->n_r * jb->n_ang;
    for (aim_int k = begin; k < end; ++k) {
        int32_t a = (int32_t)(k / n_per_atom);
        if (jb->sym_orb && jb->sym_orb->site_rep[a] != a) continue;
        int32_t rem = (int32_t)(k % n_per_atom);
        int32_t ir = rem / jb->n_ang;
        int32_t ia = rem % jb->n_ang;
        double r_val = jb->rad_r[ir];
        double w_r = jb->rad_w[ir];
        const double *d3 = jb->ang_dir3 + 3u * (size_t)ia;
        double pt[3] = {
            jb->at_xyz[3 * a + 0] + r_val * d3[0],
            jb->at_xyz[3 * a + 1] + r_val * d3[1],
            jb->at_xyz[3 * a + 2] + r_val * d3[2]
        };
        double raw_weight = w_r * jb->ang_w[ia];
        double w_bk = aim_rsp_becke_weight(jb->nat, jb->at_xyz, a, pt);
        jb->pts_xyz[3 * k + 0] = pt[0];
        jb->pts_xyz[3 * k + 1] = pt[1];
        jb->pts_xyz[3 * k + 2] = pt[2];
        if (jb->pts_raw_w) jb->pts_raw_w[k] = raw_weight;
        if (jb->pts_offset_xyz) {
            jb->pts_offset_xyz[3 * k + 0] = r_val * d3[0];
            jb->pts_offset_xyz[3 * k + 1] = r_val * d3[1];
            jb->pts_offset_xyz[3 * k + 2] = r_val * d3[2];
        }
        jb->pts_w[k] = raw_weight * w_bk;
        int32_t own = a;
        if (jb->nat > 1 && !scr) own = AIM_ERR_NOMEM;
        else if (jb->nat > 1) {
            int unresolved = 0;
            own = aim_basin_owner(jb->bf, pt, 1e-6, scr, NULL, &unresolved, NULL);
            if (own < 0 || own >= jb->nat) own = AIM_ERR_CONVERGE;
            if (unresolved) {
                /* In the exterior of the represented density the cubature
                 * point has zero measure for every electronic observable. */
                double rho = jb->bf->density(jb->bf->user, pt, scr);
                if (rho == 0.0 || jb->pts_w[k] == 0.0) {
                    jb->pts_w[k] = 0.0;
                    own = 0;
                } else own = AIM_ERR_CONVERGE;
            }
        }
        jb->pts_owner[k] = own;
    }
    free(scr);
}

/* On distinct states the basins belong to their equal-weight ensemble.
 * Store both sets of orbitals in one borrowed basis to find its maxima. */
static int32_t aim_rsp_find_attractors(const aim_wfn *w0, const aim_wfn *w1,
                                       double *xyz, double *cap)
{
    if (!w1 || w1 == w0) {
        aim_find_basin_attractors(w0, xyz, cap);
        return AIM_OK;
    }
    int n = w0->nao;
    if (w0->n_edf || w1->n_edf || w0->mo_C_im || w1->mo_C_im) return AIM_ERR_UNSUPPORTED;
    if (n <= 0 || w0->n_no <= 0 || w1->n_no <= 0 ||
        !w0->no_C || !w1->no_C || !w0->no_occ || !w1->no_occ) return AIM_ERR_ARG;
    if (w0->n_no > INT32_MAX - w1->n_no) return AIM_ERR_RANGE;
    aim_wfn ensemble = *w0;
    ensemble.n_no = w0->n_no + w1->n_no;
    if ((size_t)ensemble.n_no > SIZE_MAX / (size_t)n / sizeof(double)) return AIM_ERR_RANGE;
    ensemble.no_C = malloc((size_t)ensemble.n_no * (size_t)n * sizeof(double));
    ensemble.no_occ = malloc((size_t)ensemble.n_no * sizeof(double));
    if (!ensemble.no_C || !ensemble.no_occ) {
        free(ensemble.no_C); free(ensemble.no_occ);
        return AIM_ERR_NOMEM;
    }
    const aim_wfn *states[2] = {w0, w1};
    int offset = 0;
    for (int s = 0; s < 2; ++s) {
        int count = states[s]->n_no;
        for (int i = 0; i < count; ++i) ensemble.no_occ[offset+i] = 0.5*states[s]->no_occ[i];
        memcpy(ensemble.no_C + (size_t)offset*n, states[s]->no_C, (size_t)count*n*sizeof(double));
        offset += count;
    }
    aim_find_basin_attractors(&ensemble, xyz, cap);
    free(ensemble.no_C); free(ensemble.no_occ);
    return AIM_OK;
}

static int32_t aim_rsp_build_grid(
    aim_ctx *ctx, const aim_wfn *w0, const aim_wfn *w1, int store_nmr_offsets, aim_rsp_grid *out)
{
    memset(out, 0, sizeof(*out));
    int32_t nat = w0->n_atoms;
    if (nat <= 0 || !w0->atom_xyz) return AIM_ERR_ARG;

    double *att_cap = (double *)malloc(4u * (size_t)nat * sizeof(double));
    if (!att_cap) return AIM_ERR_NOMEM;
    double *attractors = att_cap + nat;
    int32_t status = aim_rsp_find_attractors(w0, w1, attractors, att_cap);
    if (status != AIM_OK) {
        free(att_cap);
        return status;
    }
    aim_rsp_avg_field_ctx fctx;
    fctx.w0 = w0;
    fctx.w1 = w1;
    aim_basin_field bf;
    memset(&bf, 0, sizeof(bf));
    bf.user = &fctx;
    bf.n_scratch = (aim_int)AIM_AO_JET_NCOMP(2) * (aim_int)(w0->nao > 0 ? w0->nao : 1) + 64;
    bf.log_density = aim_rsp_avg_log_density;
    bf.log_hessian = aim_rsp_avg_log_hessian;
    bf.density = aim_rsp_avg_density;
    bf.n_attr = nat;
    bf.attr_xyz = attractors;
    bf.attr_cap = att_cap;
    bf.n_center = nat;
    bf.center_xyz = w0->atom_xyz;

    int32_t capture = aim_basin_fit_capture(&bf, att_cap);
    status = capture > 0 ? AIM_ERR_CONVERGE : capture;
    if (status != AIM_OK) {
        free(att_cap);
        return status;
    }

    aim_sym_group sym_grp;
    aim_sym_orbits sym_orb;
    memset(&sym_grp, 0, sizeof(sym_grp));
    memset(&sym_orb, 0, sizeof(sym_orb));
    int have_sym = 0;
    if ((!w1 || w1 == w0) && nat > 1 &&
        aim_sym_get_wfn(ctx, w0, &sym_grp) == AIM_OK && sym_grp.n_ops > 1 &&
        aim_sym_build_orbits(&sym_grp, nat, w0->atom_xyz, 0.0, &sym_orb) == AIM_OK &&
        sym_orb.n_orbits < nat) {
        have_sym = 1;
    }

    int32_t n_r = 0, n_ang = 0;
    double *rad_r = NULL, *rad_w = NULL, *ang_d3 = NULL, *ang_w = NULL;
    status = aim_quad_build_multicenter_grid(
        ctx, AIM_QUAD_RAD_BECKE, 0.85, 80.0, &bf, nat, w0->atom_xyz,
        have_sym ? &sym_orb : NULL, 50, &n_r, &rad_r, &rad_w, &n_ang, &ang_d3, &ang_w);
    if (status != AIM_OK || n_r > INT32_MAX / n_ang ||
        (size_t)nat > SIZE_MAX / (size_t)n_r / (size_t)n_ang / (3u * sizeof(double))) {
        aim_sym_orbits_free(&sym_orb);
        aim_sym_group_free(&sym_grp);
        free(rad_r); free(rad_w); free(ang_d3); free(ang_w); free(att_cap);
        return (status != AIM_OK) ? status : AIM_ERR_RANGE;
    }
    aim_int tot_pts = (aim_int)nat * (aim_int)n_r * (aim_int)n_ang;
    double *pts_xyz = (double *)malloc(3u * (size_t)tot_pts * sizeof(double));
    double *pts_w = (double *)malloc((size_t)tot_pts * sizeof(double));
    double *pts_raw_w = store_nmr_offsets ? (double *)malloc((size_t)tot_pts * sizeof(double)) : NULL;
    double *pts_offset_xyz = store_nmr_offsets ? (double *)malloc(3u * (size_t)tot_pts * sizeof(double)) : NULL;
    int32_t *pts_owner = (int32_t *)malloc((size_t)tot_pts * sizeof(int32_t));
    if (!pts_xyz || !pts_w || (store_nmr_offsets && (!pts_raw_w || !pts_offset_xyz)) || !pts_owner) {
        aim_sym_orbits_free(&sym_orb);
        aim_sym_group_free(&sym_grp);
        free(rad_r); free(rad_w); free(ang_d3); free(ang_w);
        free(att_cap); free(pts_xyz); free(pts_w); free(pts_raw_w); free(pts_offset_xyz); free(pts_owner);
        return AIM_ERR_NOMEM;
    }

    aim_rsp_grid_job jb;
    jb.nat = nat; jb.at_xyz = w0->atom_xyz;
    jb.n_r = n_r; jb.n_ang = n_ang;
    jb.rad_r = rad_r; jb.rad_w = rad_w;
    jb.ang_dir3 = ang_d3; jb.ang_w = ang_w;
    jb.bf = &bf;
    jb.pts_xyz = pts_xyz; jb.pts_w = pts_w; jb.pts_raw_w = pts_raw_w;
    jb.pts_offset_xyz = pts_offset_xyz; jb.pts_owner = pts_owner;
    jb.sym_orb = have_sym ? &sym_orb : NULL;
    aim_parallel_for(ctx, tot_pts, aim_rsp_grid_worker, &jb);

    free(rad_r); free(rad_w);
    free(ang_d3); free(ang_w); free(att_cap);

    if (status != AIM_OK) {
        aim_sym_orbits_free(&sym_orb);
        aim_sym_group_free(&sym_grp);
        free(pts_xyz); free(pts_w); free(pts_raw_w); free(pts_offset_xyz); free(pts_owner);
        return status;
    }
    const aim_int n_per_atom = (aim_int)n_r * (aim_int)n_ang;
    for (aim_int k = 0; k < tot_pts; ++k) {
        int32_t a = (int32_t)(k / n_per_atom);
        if (have_sym && sym_orb.site_rep[a] != a) continue;
        if (pts_owner[k] < 0 || !isfinite(pts_w[k])) {
            status = pts_owner[k] < 0 ? pts_owner[k] : AIM_ERR_NOMEM;
            aim_sym_orbits_free(&sym_orb);
            aim_sym_group_free(&sym_grp);
            free(pts_xyz); free(pts_w); free(pts_raw_w); free(pts_offset_xyz); free(pts_owner);
            return status;
        }
    }
    if (have_sym) {
        for (int32_t a = 0; a < nat; ++a) {
            int32_t rep = sym_orb.site_rep[a];
            if (rep == a) continue;
            const aim_sym_op *op = &sym_grp.ops[sym_orb.site_rep_op[a]];
            for (aim_int q = 0; q < n_per_atom; ++q) {
                aim_int k = (aim_int)a * n_per_atom + q;
                aim_int k_rep = (aim_int)rep * n_per_atom + q;
                aim_sym_apply_point(op, sym_grp.com, pts_xyz + 3 * k_rep, pts_xyz + 3 * k);
                pts_w[k] = pts_w[k_rep];
                if (pts_raw_w) pts_raw_w[k] = pts_raw_w[k_rep];
                if (pts_offset_xyz)
                    aim_sym_apply_vec(op, pts_offset_xyz + 3 * k_rep, pts_offset_xyz + 3 * k);
                int32_t own_rep = pts_owner[k_rep];
                int32_t own = (op->atom_perm && own_rep >= 0 && own_rep < nat) ? op->atom_perm[own_rep] : own_rep;
                if (own < 0 || own >= nat) own = AIM_ERR_CONVERGE;
                pts_owner[k] = own;
            }
        }
        for (aim_int k = 0; k < tot_pts; ++k) {
            if (pts_owner[k] < 0 || !isfinite(pts_w[k])) {
                status = pts_owner[k] < 0 ? pts_owner[k] : AIM_ERR_NOMEM;
                aim_sym_orbits_free(&sym_orb);
                aim_sym_group_free(&sym_grp);
                free(pts_xyz); free(pts_w); free(pts_raw_w); free(pts_offset_xyz); free(pts_owner);
                return status;
            }
        }
    }
    aim_sym_orbits_free(&sym_orb);
    aim_sym_group_free(&sym_grp);
    out->n_atoms = nat;
    out->n_radial = n_r;
    out->n_angular = n_ang;
    out->n_per_center = n_per_atom;
    out->n_pts = tot_pts;
    out->pts_xyz = pts_xyz;
    out->pts_w = pts_w;
    out->pts_raw_w = pts_raw_w;
    out->pts_offset_xyz = pts_offset_xyz;
    out->pts_owner = pts_owner;
    return AIM_OK;
}

static void aim_rsp_free_grid(aim_rsp_grid *g)
{
    if (!g) return;
    free(g->pts_xyz);
    free(g->pts_w);
    free(g->pts_raw_w);
    free(g->pts_offset_xyz);
    free(g->pts_owner);
    memset(g, 0, sizeof(*g));
}

/* Compute Lowdin orthonormal MO spectrum & eigenvectors (row-major C_mo[orb * nao + mu])
 * on the molecule's canonical one-electron Fock/Hcore operator S^{-1/2} H S^{-1/2}. */
static int32_t aim_rsp_solve_mo_spectrum(
    const aim_wfn *wfn, const double *fock, double *C_mo_out, double *eps_out, double *S_out)
{
    int32_t nao = wfn->nao;
    size_t nn = (size_t)nao * (size_t)nao;
    double *T = (double *)calloc(nn, sizeof(double));
    double *V = (double *)calloc(nn, sizeof(double));
    double *H = (double *)calloc(nn, sizeof(double));
    double *seval = (double *)calloc((size_t)nao, sizeof(double));
    double *sevec = (double *)calloc(nn, sizeof(double));
    double *X = (double *)calloc(nn, sizeof(double));
    double *H_ortho = (double *)calloc(nn, sizeof(double));
    double *evec_o = (double *)calloc(nn, sizeof(double));
    if (!T || !V || !H || !seval || !sevec || !X || !H_ortho || !evec_o) {
        free(T); free(V); free(H); free(seval); free(sevec); free(X); free(H_ortho); free(evec_o);
        return AIM_ERR_NOMEM;
    }

    int32_t rc = aim_md_int1e(wfn, S_out, T, V);
    if (rc == AIM_OK) {
        rc = aim_dcopy((int32_t)nn, fock ? fock : T, H);
        if (rc == AIM_OK && !fock) rc = aim_daxpy((int32_t)nn, 1.0, V, H);
    }
    if (rc == AIM_OK) {
        rc = aim_dsyev(nao, S_out, seval, sevec);
        if (rc == AIM_OK && !(seval[0] > 1e-10 * seval[nao - 1])) rc = AIM_ERR_PRECISION;
        if (rc == AIM_OK) {
            /* Build Lowdin symmetric orthogonalizer X = U s^{-1/2} U^T (V[:, m] = sevec[i * nao + m]) */
            for (int32_t i = 0; i < nao; ++i)
                for (int32_t m = 0; m < nao; ++m)
                    T[(size_t)i * (size_t)nao + (size_t)m] =
                        sevec[(size_t)i * (size_t)nao + (size_t)m] / sqrt(seval[m]);
            rc = aim_dgemm(0, 1, nao, nao, nao, 1.0, T, sevec, 0.0, X);
            /* T and V are free scratch once H has been assembled. */
            if (rc == AIM_OK) rc = aim_dgemm(0, 0, nao, nao, nao, 1.0, H, X, 0.0, T);
            if (rc == AIM_OK) rc = aim_dgemm(0, 0, nao, nao, nao, 1.0, X, T, 0.0, H_ortho);
            if (rc == AIM_OK) rc = aim_dsyev(nao, H_ortho, eps_out, evec_o);
            /* Orbitals are rows; X is symmetric. */
            if (rc == AIM_OK) rc = aim_dgemm(1, 0, nao, nao, nao, 1.0, evec_o, X, 0.0, C_mo_out);
        }
    }

    free(T); free(V); free(H); free(seval); free(sevec); free(X); free(H_ortho); free(evec_o);
    return rc;
}

static void aim_rsp_center_of_charge(const aim_wfn *wfn, double coc[3])
{
    coc[0] = coc[1] = coc[2] = 0.0;
    double zsum = 0.0;
    for (int32_t a = 0; a < wfn->n_atoms; ++a) {
        double w = wfn->atomic_Z ? fmax(wfn->atomic_Z[a], 0.0) : 0.0;
        coc[0] += w * wfn->atom_xyz[3 * a + 0];
        coc[1] += w * wfn->atom_xyz[3 * a + 1];
        coc[2] += w * wfn->atom_xyz[3 * a + 2];
        zsum += w;
    }
    if (zsum > 0.0) {
        coc[0] /= zsum; coc[1] /= zsum; coc[2] /= zsum;
    } else if (wfn->n_atoms > 0) {
        for (int32_t a=0; a<wfn->n_atoms; ++a)
            for (int d=0; d<3; ++d) coc[d]+=wfn->atom_xyz[3*a+d]/wfn->n_atoms;
    }
}

int32_t aim_eval_state_interaction(
    aim_ctx *ctx,
    const aim_wfn *wfn_0,
    const aim_wfn *wfn_1,
    const double *tdm_ao_opt,
    double delta_E_au,
    aim_state_interaction_atom *atoms_out,
    aim_state_interaction_report *rep_out)
{
    if (!wfn_0 || wfn_0->n_atoms <= 0 || wfn_0->nao <= 0) return AIM_ERR_ARG;
    if (!isfinite(delta_E_au) || (tdm_ao_opt && delta_E_au <= 0.0)) return AIM_ERR_ARG;
    const aim_wfn *w1 = wfn_1 ? wfn_1 : wfn_0;
    if (w1->nao != wfn_0->nao || w1->n_atoms != wfn_0->n_atoms) return AIM_ERR_ARG;
    /* the magnetic transition moment m = <0|L|1> / (2c) uses the speed of light of the states; two states that declare
     * different values have no common transition operator */
    const double c_au = aim_wfn_c_au(wfn_0);
    if (aim_wfn_c_au(w1) != c_au) return AIM_ERR_ARG;
    if (w1 != wfn_0) {
        if (memcmp(wfn_0->atom_xyz,w1->atom_xyz,3u*(size_t)w1->n_atoms*sizeof(double)) ||
            memcmp(wfn_0->atomic_Z,w1->atomic_Z,(size_t)w1->n_atoms*sizeof(double)) ||
            memcmp(wfn_0->ao_term_off,w1->ao_term_off,((size_t)w1->nao+1u)*sizeof(int32_t))) return AIM_ERR_ARG;
        for (int t=0; t<w1->ao_term_off[w1->nao]; ++t) {
            const aim_prim_term *a=wfn_0->terms+t, *b=w1->terms+t;
            if (a->alpha != b->alpha || a->weight != b->weight ||
                memcmp(a->center,b->center,sizeof(a->center)) || memcmp(a->exp_xyz,b->exp_xyz,sizeof(a->exp_xyz)))
                return AIM_ERR_ARG;
        }
    }

    int32_t nat = wfn_0->n_atoms;
    int32_t nao = wfn_0->nao;
    if ((size_t)nao > SIZE_MAX / (size_t)nao / (3u*sizeof(double)) ||
        (size_t)nat > SIZE_MAX / (9u*sizeof(double))) return AIM_ERR_RANGE;
    size_t nn = (size_t)nao * (size_t)nao;
    if (nn > (size_t)INT32_MAX) return AIM_ERR_RANGE;

    double *S = (double *)calloc(nn, sizeof(double));
    double *gamma01 = (double *)calloc(nn, sizeof(double));
    double *dip = (double *)calloc(3u * nn, sizeof(double));
    double *lin = (double *)calloc(3u * nn, sizeof(double));
    double *ang = (double *)calloc(3u * nn, sizeof(double));
    if (!S || !gamma01 || !dip || !lin || !ang) {
        free(S); free(gamma01); free(dip); free(lin); free(ang);
        return AIM_ERR_NOMEM;
    }

    double coc[3] = {0.0, 0.0, 0.0};
    aim_rsp_center_of_charge(wfn_0, coc);

    int32_t rc = aim_md_int1e(wfn_0, S, NULL, NULL);
    if (rc == AIM_OK) rc = aim_md_int1e_multipole(wfn_0, coc, 1, dip, NULL);
    if (rc == AIM_OK) rc = aim_md_int1e_momentum(wfn_0, coc, lin, ang);
    if (rc != AIM_OK) {
        free(S); free(gamma01); free(dip); free(lin); free(ang);
        return rc;
    }

    double dE = delta_E_au;
    if (tdm_ao_opt) {
        memcpy(gamma01, tdm_ao_opt, nn * sizeof(double));
    } else {
        double *C_mo = (double *)calloc(nn, sizeof(double));
        double *eps = (double *)calloc((size_t)nao, sizeof(double));
        double *S_tmp = (double *)calloc(nn, sizeof(double));
        if (!C_mo || !eps || !S_tmp) {
            free(C_mo); free(eps); free(S_tmp);
            free(S); free(gamma01); free(dip); free(lin); free(ang);
            return AIM_ERR_NOMEM;
        }
        rc = aim_rsp_solve_mo_spectrum(wfn_0, NULL, C_mo, eps, S_tmp);
        free(S_tmp);
        if (rc != AIM_OK) {
            free(C_mo); free(eps);
            free(S); free(gamma01); free(dip); free(lin); free(ang);
            return rc;
        }
        int32_t n_occ = (int32_t)ceil(0.5 * wfn_0->nelec);
        if (n_occ < 1 || n_occ >= nao) {
            free(C_mo); free(eps);
            free(S); free(gamma01); free(dip); free(lin); free(ang);
            return AIM_ERR_UNSUPPORTED;
        }
        int32_t homo = n_occ - 1;
        int32_t lumo = (n_occ < nao) ? n_occ : (nao - 1);
        /* Pick first LUMO with nonzero dipole transition along z/x/y if degenerate */
        int32_t n_candidates = nao - lumo;
        if (n_candidates > 4) n_candidates = 4;
        size_t panel_count = (size_t)nao * (size_t)n_candidates;
        double *candidate = (double *)malloc(panel_count * sizeof(double));
        double *projected = (double *)malloc(panel_count * sizeof(double));
        double *moments = (double *)calloc(3u * (size_t)n_candidates, sizeof(double));
        if (!candidate || !projected || !moments) {
            free(candidate); free(projected); free(moments);
            free(C_mo); free(eps);
            free(S); free(gamma01); free(dip); free(lin); free(ang);
            return AIM_ERR_NOMEM;
        }
        for (int32_t nu = 0; nu < nao; ++nu)
            for (int32_t q = 0; q < n_candidates; ++q)
                candidate[(size_t)nu * (size_t)n_candidates + (size_t)q] =
                    C_mo[(size_t)(lumo + q) * (size_t)nao + (size_t)nu];
        for (int c = 0; c < 3 && rc == AIM_OK; ++c) {
            rc = aim_dgemm(0, 0, nao, n_candidates, nao, 1.0, dip + (size_t)c * nn,
                           candidate, 0.0, projected);
            if (rc == AIM_OK)
                rc = aim_dgemm(1, 0, 1, n_candidates, nao, 1.0,
                               C_mo + (size_t)homo * (size_t)nao, projected, 0.0,
                               moments + (size_t)c * (size_t)n_candidates);
        }
        if (rc != AIM_OK) {
            free(candidate); free(projected); free(moments);
            free(C_mo); free(eps);
            free(S); free(gamma01); free(dip); free(lin); free(ang);
            return rc;
        }
        int32_t pick_l = lumo;
        double best_osc = -1.0;
        for (int32_t q = 0; q < n_candidates; ++q) {
            double d2 = 0.0;
            for (int c = 0; c < 3; ++c) {
                double m = moments[(size_t)c * (size_t)n_candidates + (size_t)q];
                d2 += m * m;
            }
            if (d2 > best_osc) { best_osc = d2; pick_l = lumo + q; }
        }
        free(candidate); free(projected); free(moments);
        if (delta_E_au <= 0.0) {
            dE = eps[pick_l] - eps[homo];
        }
        const double transition_weight = (wfn_0->nelec > 2.0 * n_occ - 1.0) ? sqrt(2.0) : 1.0;
        for (int32_t mu = 0; mu < nao; ++mu) {
            for (int32_t nu = 0; nu < nao; ++nu) {
                gamma01[(size_t)mu * (size_t)nao + (size_t)nu] =
                    transition_weight * C_mo[(size_t)homo * (size_t)nao + (size_t)mu] *
                    C_mo[(size_t)pick_l * (size_t)nao + (size_t)nu];
            }
        }
        free(C_mo);
        free(eps);
    }

    double ov01 = 0.0;
    double mu_ex[3] = {0.0, 0.0, 0.0};
    double p_ex[3] = {0.0, 0.0, 0.0};
    double m_ex[3] = {0.0, 0.0, 0.0};
    rc = aim_ddot((int32_t)nn, gamma01, S, &ov01);
    for (int c = 0; c < 3 && rc == AIM_OK; ++c) {
        double dipole = 0.0, momentum = 0.0, angular = 0.0;
        rc = aim_ddot((int32_t)nn, gamma01, dip + (size_t)c * nn, &dipole);
        if (rc == AIM_OK) rc = aim_ddot((int32_t)nn, gamma01, lin + (size_t)c * nn, &momentum);
        if (rc == AIM_OK) rc = aim_ddot((int32_t)nn, gamma01, ang + (size_t)c * nn, &angular);
        /* Transition dipole <0|-r|1> in atomic units; p velocity; m = <0|L|1> / (2c). */
        mu_ex[c] = -dipole;
        p_ex[c] = momentum;
        m_ex[c] = angular / (2.0 * c_au);
    }
    if (rc != AIM_OK) {
        free(S); free(gamma01); free(dip); free(lin); free(ang);
        return rc;
    }

    aim_rsp_grid grid;
    rc = aim_rsp_build_grid(ctx, wfn_0, w1, 0, &grid);
    if (rc != AIM_OK) {
        free(S); free(gamma01); free(dip); free(lin); free(ang);
        return rc;
    }

    double *q_acc = (double *)calloc((size_t)nat, sizeof(double));
    double *d_loc = (double *)calloc(3u * (size_t)nat, sizeof(double));
    double *j_acc = (double *)calloc(3u * (size_t)nat, sizeof(double));
    double *m_loc = (double *)calloc(3u * (size_t)nat, sizeof(double));
    double *ao_j = (double *)calloc(4u * (size_t)nao, sizeof(double));
    if (!q_acc || !d_loc || !j_acc || !m_loc || !ao_j) {
        free(q_acc); free(d_loc); free(j_acc); free(m_loc); free(ao_j);
        aim_rsp_free_grid(&grid);
        free(S); free(gamma01); free(dip); free(lin); free(ang);
        return AIM_ERR_NOMEM;
    }

    for (aim_int k = 0; k < grid.n_pts; ++k) {
        double w = grid.pts_w[k];
        if (w <= 1e-22) continue;
        const double *pt = grid.pts_xyz + 3 * k;
        int32_t a = grid.pts_owner[k];
        if (aim_eval_ao_jet(wfn_0, pt, 1, ao_j) != AIM_OK) continue;

        double rho01 = 0.0;
        double grad_j[3] = {0.0, 0.0, 0.0};
        for (int32_t mu = 0; mu < nao; ++mu) {
            double c0 = ao_j[mu];
            double g0x = ao_j[1 * nao + mu], g0y = ao_j[2 * nao + mu], g0z = ao_j[3 * nao + mu];
            for (int32_t nu = 0; nu < nao; ++nu) {
                double gmn = gamma01[(size_t)mu * (size_t)nao + (size_t)nu];
                if (fabs(gmn) < 1e-18) continue;
                double c1 = ao_j[nu];
                double g1x = ao_j[1 * nao + nu], g1y = ao_j[2 * nao + nu], g1z = ao_j[3 * nao + nu];
                rho01 += gmn * c0 * c1;
                grad_j[0] += 0.5 * gmn * (c0 * g1x - c1 * g0x);
                grad_j[1] += 0.5 * gmn * (c0 * g1y - c1 * g0y);
                grad_j[2] += 0.5 * gmn * (c0 * g1z - c1 * g0z);
            }
        }
        double dr[3] = {
            pt[0] - wfn_0->atom_xyz[3 * a + 0],
            pt[1] - wfn_0->atom_xyz[3 * a + 1],
            pt[2] - wfn_0->atom_xyz[3 * a + 2]
        };
        /* Electronic transition charge q^{01} = -int rho^{01} dV */
        q_acc[a] -= w * rho01;
        d_loc[3 * a + 0] -= w * dr[0] * rho01;
        d_loc[3 * a + 1] -= w * dr[1] * rho01;
        d_loc[3 * a + 2] -= w * dr[2] * rho01;

        j_acc[3 * a + 0] += w * grad_j[0];
        j_acc[3 * a + 1] += w * grad_j[1];
        j_acc[3 * a + 2] += w * grad_j[2];

        double scale_m = w / (2.0 * c_au);
        m_loc[3 * a + 0] += scale_m * (dr[1] * grad_j[2] - dr[2] * grad_j[1]);
        m_loc[3 * a + 1] += scale_m * (dr[2] * grad_j[0] - dr[0] * grad_j[2]);
        m_loc[3 * a + 2] += scale_m * (dr[0] * grad_j[1] - dr[1] * grad_j[0]);
    }

    double mu_sum_tot[3] = {0.0, 0.0, 0.0};
    double m_sum_tot[3] = {0.0, 0.0, 0.0};
    double sum_q_tot = 0.0;
    for (int32_t a = 0; a < nat; ++a) {
        double ra[3] = {
            wfn_0->atom_xyz[3 * a + 0] - coc[0],
            wfn_0->atom_xyz[3 * a + 1] - coc[1],
            wfn_0->atom_xyz[3 * a + 2] - coc[2]
        };
        double qa = q_acc[a];
        sum_q_tot += qa;

        const double *dl = d_loc + 3 * a;
        double df[3] = {ra[0] * qa, ra[1] * qa, ra[2] * qa};

        double mf[3] = {
            (ra[1] * j_acc[3 * a + 2] - ra[2] * j_acc[3 * a + 1]) / (2.0 * c_au),
            (ra[2] * j_acc[3 * a + 0] - ra[0] * j_acc[3 * a + 2]) / (2.0 * c_au),
            (ra[0] * j_acc[3 * a + 1] - ra[1] * j_acc[3 * a + 0]) / (2.0 * c_au)
        };
        for (int c = 0; c < 3; ++c) {
            mu_sum_tot[c] += dl[c] + df[c];
            m_sum_tot[c]  += m_loc[3 * a + c] + mf[c];
        }
        if (atoms_out) {
            atoms_out[a].atom_index = a;
            atoms_out[a].q_trans = qa;
            for (int c = 0; c < 3; ++c) {
                atoms_out[a].dipole_local[c] = dl[c];
                atoms_out[a].dipole_flux_ct[c] = df[c];
                atoms_out[a].dipole_total[c] = dl[c] + df[c];
                atoms_out[a].mag_dipole_local[c] = m_loc[3 * a + c];
                atoms_out[a].mag_dipole_flux[c] = mf[c];
                atoms_out[a].mag_dipole_total[c] = m_loc[3 * a + c] + mf[c];
            }
        }
    }

    if (rep_out) {
        memset(rep_out, 0, sizeof(*rep_out));
        rep_out->n_atoms = nat;
        rep_out->delta_E_au = dE;
        rep_out->overlap_01 = ov01;
        rep_out->sum_q_trans = sum_q_tot;
        double mu2 = 0.0, rot = 0.0, err_mu = 0.0, err_m = 0.0;
        for (int c = 0; c < 3; ++c) {
            rep_out->mu_length_exact[c] = mu_ex[c];
            rep_out->mu_length_basin_sum[c] = mu_sum_tot[c];
            rep_out->p_velocity_exact[c] = p_ex[c];
            rep_out->m_magnetic_exact[c] = m_ex[c];
            rep_out->m_magnetic_basin_sum[c] = m_sum_tot[c];
            mu2 += mu_ex[c] * mu_ex[c];
            rot += mu_ex[c] * m_ex[c];
            err_mu += fabs(mu_ex[c] - mu_sum_tot[c]);
            err_m  += fabs(m_ex[c] - m_sum_tot[c]);
        }
        rep_out->oscillator_strength_len = (2.0 / 3.0) * dE * mu2;
        rep_out->rotatory_strength_cgs_au = rot;
        rep_out->closure_error_mu = err_mu;
        rep_out->closure_error_mag = err_m;
    }

    free(q_acc); free(d_loc); free(j_acc); free(m_loc); free(ao_j);
    aim_rsp_free_grid(&grid);
    free(S); free(gamma01); free(dip); free(lin); free(ang);
    return AIM_OK;
}

/* The augmented functions eta_{d,mu}=(r-R_mu)_d chi_mu are used only in
 * integrals and currents. They are never extra variational orbitals. */
static int32_t aim_rsp_london_basis(const aim_wfn *w, aim_wfn *e)
{
    int n = w->nao, nt = w->ao_term_off[n];
    if (n > (INT32_MAX - 1) / 4 || nt <= 0 || nt > INT32_MAX / 4 || (size_t)nt > SIZE_MAX / 4 / sizeof(*w->terms))
        return AIM_ERR_RANGE;
    *e = *w;
    e->nao = 4 * n;
    /* The extended basis changes primitive powers, so a shallow-copied
     * center/exponent ordering from the source wavefunction is stale. This
     * temporary basis uses the safe direct evaluator. */
    e->jet_group_count = 0;
    e->jet_group_rep = NULL;
    e->jet_term_group = NULL;
    e->terms = calloc(4u * (size_t)nt, sizeof(*e->terms));
    e->ao_term_off = calloc(4u * (size_t)n + 1u, sizeof(*e->ao_term_off));
    if (!e->terms || !e->ao_term_off)
        return AIM_ERR_NOMEM;
    for (int block = 0; block < 4; ++block) {
        for (int mu = 0; mu < n; ++mu) {
            int start = w->ao_term_off[mu], end = w->ao_term_off[mu + 1];
            if (end <= start)
                return AIM_ERR_ARG;
            e->ao_term_off[block * n + mu] = block * nt + start;
            for (int t = start; t < end; ++t) {
                aim_prim_term term = w->terms[t];
                for (int d = 0; d < 3; ++d) {
                    if (term.center[d] != w->terms[start].center[d] || term.exp_xyz[d] > 3)
                        return AIM_ERR_UNSUPPORTED;
                }
                if (block)
                    ++term.exp_xyz[block - 1];
                e->terms[block * nt + t] = term;
            }
        }
    }
    e->ao_term_off[4 * n] = 4 * nt;
    return AIM_OK;
}

/* Transform a row-major AO operator as M = C A C^T, where each row of C is
 * one canonical orbital. out may equal A: A is consumed by the first GEMM,
 * and the second GEMM writes out only after that read has completed. */
static int32_t aim_rsp_transform_mo(int n, const double *C, const double *A,
                                    double *work, double *out)
{
    int32_t rc = aim_dgemm(0, 0, n, n, n, 1.0, C, A, 0.0, work);
    if (rc == AIM_OK) rc = aim_dgemm(0, 1, n, n, n, 1.0, work, C, 0.0, out);
    return rc;
}

/* Add the imaginary derivative of the Hermitian one-body density
 * D = sum_i n_i C_i C_i^dagger for one imaginary orbital rotation. */
static int32_t aim_rsp_rotation_density(int n, int stride, const double *C, int p, int i, double coeff, double *D)
{
    if (n < 0 || stride < n || p < 0 || p >= n || i < 0 || i >= n || !C || (n > 0 && !D))
        return AIM_ERR_ARG;
    const double *cp = C + (size_t)p * n, *ci = C + (size_t)i * n;
    int32_t rc = aim_dger(n, n, coeff, cp, ci, D, stride);
    if (rc == AIM_OK) rc = aim_dger(n, n, -coeff, ci, cp, D, stride);
    return rc;
}

static int aim_rsp_spin_labels_supported(const aim_wfn *w, int single)
{
    if (!w || !w->no_spin) return 1;
    uint8_t channel = AIM_SPIN_ANY;
    for (int32_t i = 0; i < w->n_no; ++i) {
        uint8_t spin = w->no_spin[i];
        if (spin == AIM_SPIN_ANY) continue;
        if (!single || (spin != AIM_SPIN_ALPHA && spin != AIM_SPIN_BETA)) return 0;
        if (channel != AIM_SPIN_ANY && channel != spin) return 0;
        channel = spin;
    }
    return 1;
}

/* The constructors attach this exact zero-pair correction to one-electron
 * determinants. It is safe for response because the single-electron branch
 * below never forms Coulomb or exchange response integrals. */
static int aim_rsp_exact_one_electron_cumulant(const aim_wfn *w)
{
    if (!w || fabs(w->nelec - 1.0) > 1e-6 || w->n_xc_modes != 1 || !w->xc_lambdas ||
        !w->xc_ao_mats || !w->dm1_ao || w->xc_tier != AIM_XC_NONE ||
        fabs(w->xc_lambdas[0] + 1.0) > 64.0 * DBL_EPSILON)
        return 0;
    size_t n2 = (size_t)w->nao * (size_t)w->nao;
    for (size_t i = 0; i < n2; ++i) {
        double d = w->dm1_ao[i], x = w->xc_ao_mats[i];
        if (!isfinite(d) || !isfinite(x) || fabs(x - d) > 64.0 * DBL_EPSILON * (1.0 + fabs(d)))
            return 0;
    }
    return 1;
}

/* The closed-shell geometry and host constructors attach this provenance
 * marker only after building the exact RHF exchange cumulant from a
 * determinant. London CPHF below forms its own Coulomb/exchange kernel, so
 * that exact pair metadata is compatible with the response path; correlated
 * or otherwise unclassified cumulants remain unsupported. */
static int aim_rsp_exact_rhf_determinant_exchange(const aim_wfn *w)
{
    if (!w || w->xc_is_det_exchange != 1 || w->xc_tier != AIM_XC_HF_EXCHANGE ||
        w->xc_trunc_residual != 0.0 || w->no_exchange || w->mo_C_im || !w->no_occ ||
        !w->xc_lambdas || !w->xc_det_mode_a || !w->xc_det_mode_b ||
        (!w->xc_ao_mats && !aim_wfn_xc_mode_r1(w, 0, NULL, NULL, NULL)))
        return 0;
    size_t n_doubly = 0;
    for (int32_t i = 0; i < w->n_no; ++i) {
        double occ = w->no_occ[i];
        if (fabs(occ - 2.0) <= 1e-8) ++n_doubly;
        else if (fabs(occ) > 1e-8) return 0;
    }
    if (n_doubly == 0 || n_doubly > SIZE_MAX / (n_doubly + 1u)) return 0;
    size_t expected = n_doubly * (n_doubly + 1u) / 2u;
    if (expected != (size_t)w->n_xc_modes) return 0;
    size_t mode = 0;
    for (int32_t i = 0; i < w->n_no; ++i) {
        if (fabs(w->no_occ[i] - 2.0) > 1e-8) continue;
        for (int32_t j = i; j < w->n_no; ++j) {
            if (fabs(w->no_occ[j] - 2.0) > 1e-8) continue;
            if (w->xc_det_mode_a[mode] != i || w->xc_det_mode_b[mode] != j ||
                fabs(w->xc_lambdas[mode] + 2.0) > 64.0 * DBL_EPSILON)
                return 0;
            ++mode;
        }
    }
    return mode == expected;
}

static int32_t aim_rsp_london_cphf(aim_ctx *ctx, const aim_wfn *w, const aim_wfn *e, const double origin[3], double *D1,
                                   double chi[9], double *min_curvature, int32_t *n_negative)
{
    int n = w->nao, m = e->nao;
    if (n <= 0 || n > (INT32_MAX-1)/4 || m != 4*n ||
        (size_t)m > SIZE_MAX / (size_t)m / (3u*sizeof(double))) return AIM_ERR_RANGE;
    size_t nn = (size_t)n * n, mm = (size_t)m * m;
    if (nn > INT32_MAX || mm > INT32_MAX) return AIM_ERR_RANGE;
    const double c_au = aim_wfn_c_au(w); /* the c of the state: the magnetic perturbation and the diamagnetic term */
    int single = fabs(w->nelec - 1.0) < 1e-6, no = 0;
    double occ = single ? 1.0 : 2.0;
    if (!w->dm1_ao || !w->no_occ || w->wfx_is_spinor || w->mo_C_im || w->n_edf ||
        w->no_exchange || (w->n_xc_modes &&
                           !((single && aim_rsp_exact_one_electron_cumulant(w)) ||
                             (!single && aim_rsp_exact_rhf_determinant_exchange(w)))) ||
        w->n_freq1 || w->n_freq2 || w->nuclear_vel ||
        w->em_n_pulse_modes || w->em_has_vec_potential || w->em_london_giao ||
        w->em_has_gauge_origin || w->has_ext_field_frame)
        return AIM_ERR_UNSUPPORTED;
    if (!aim_rsp_spin_labels_supported(w, single)) return AIM_ERR_UNSUPPORTED;
    for (int d = 0; d < 3; ++d)
        if (w->ext_efield[d] != 0.0 || w->ext_bfield[d] != 0.0)
            return AIM_ERR_UNSUPPORTED;
    for (int i = 0; i < w->n_no; ++i) {
        if (fabs(w->no_occ[i] - occ) < 1e-6)
            ++no;
        else if (fabs(w->no_occ[i]) > 1e-6)
            return AIM_ERR_UNSUPPORTED;
    }
    if (no < 1 || no > n || fabs(no * occ - w->nelec) > 1e-6)
        return AIM_ERR_UNSUPPORTED;
    if (n - no && no > INT32_MAX / (n - no))
        return AIM_ERR_RANGE;
    int nv = n - no, nrot = no * nv;
    size_t nr = nrot ? (size_t)nrot : 1u;
    if (nr > SIZE_MAX / nr / sizeof(double))
        return AIM_ERR_RANGE;
    int32_t rc = AIM_ERR_NOMEM;
    double *S = calloc(mm, sizeof(double)), *F = calloc(mm, sizeof(double)), *V = calloc(mm, sizeof(double));
    double *D = calloc(mm, sizeof(double)), *J = calloc(mm, sizeof(double)), *K = calloc(mm, sizeof(double));
    double *ang = calloc(3u * mm, sizeof(double)), *q2 = calloc(6u * nn, sizeof(double));
    double *g = calloc(9u * (size_t)n, sizeof(double)), *F0 = calloc(nn, sizeof(double));
    double *S0 = calloc(nn, sizeof(double)), *C = calloc(nn, sizeof(double)), *eps = calloc((size_t)n, sizeof(double));
    double *s1 = calloc(nn, sizeof(double)), *f1 = calloc(nn, sizeof(double)), *trial = calloc(nn, sizeof(double));
    double *response = calloc(nn, sizeof(double)), *A = calloc(nr * nr, sizeof(double));
    double *rhs = calloc(3u * nr, sizeof(double)), *X = calloc(3u * nr, sizeof(double));
    aim_ints *base_i = NULL, *ext_i = NULL;
    if (!S || !F || !V || !D || !J || !K || !ang || !q2 || !g || !F0 || !S0 || !C || !eps || !s1 || !f1 || !trial ||
        !response || !A || !rhs || !X)
        goto done;
    rc = aim_md_int1e(e, S, F, V);
    if (rc != AIM_OK)
        goto done;
    rc = aim_md_int1e_momentum(e, origin, NULL, ang);
    if (rc != AIM_OK)
        goto done;
    rc = aim_md_int1e_multipole(w, origin, 2, NULL, q2);
    if (rc != AIM_OK)
        goto done;
    for (int mu = 0; mu < n; ++mu) {
        const double *r = w->terms[w->ao_term_off[mu]].center;
        for (int b = 0; b < 3; ++b) {
            int j = (b + 1) % 3, k = (b + 2) % 3;
            g[((size_t)b * 3 + j) * n + mu] = -(r[k] - origin[k]) / (2 * c_au);
            g[((size_t)b * 3 + k) * n + mu] = (r[j] - origin[j]) / (2 * c_au);
        }
        memcpy(D + (size_t)mu * m, w->dm1_ao + (size_t)mu * n, (size_t)n * sizeof(double));
    }
    if (!single) {
        base_i = aim_ints_create(w);
        ext_i = aim_ints_create(e);
        if (!base_i || !ext_i) {
            rc = AIM_ERR_NOMEM;
            goto done;
        }
        rc = aim_ints_jk(ctx, ext_i, 1, D, 0.0, J, K, NULL);
        if (rc != AIM_OK)
            goto done;
    }
    rc = aim_daxpy((int32_t)mm, 1.0, V, F);
    if (rc == AIM_OK) rc = aim_daxpy((int32_t)mm, 1.0, J, F);
    if (rc == AIM_OK) rc = aim_daxpy((int32_t)mm, -0.5, K, F);
    if (rc != AIM_OK)
        goto done;
    for (int mu = 0; mu < n; ++mu)
        memcpy(F0 + (size_t)mu * n, F + (size_t)mu * m, (size_t)n * sizeof(double));
    rc = aim_rsp_solve_mo_spectrum(w, F0, C, eps, S0);
    if (rc != AIM_OK)
        goto done;
    /* A supplied nonstationary or excited determinant does not define this
     * ground-state response. Compare the occupied projector in the S metric. */
    rc = aim_dgemm(1, 0, n, n, no, occ, C, C, 0.0, trial);
    if (rc == AIM_OK) rc = aim_daxpy((int32_t)nn, -1.0, w->dm1_ao, trial);
    if (rc != AIM_OK)
        goto done;
    rc = aim_dgemm(0, 0, n, n, n, 1.0, trial, S0, 0.0, response);
    if (rc != AIM_OK)
        goto done;
    rc = aim_dgemm(0, 0, n, n, n, 1.0, response, response, 0.0, trial);
    if (rc != AIM_OK)
        goto done;
    double tr = 0.0;
    for (int mu = 0; mu < n; ++mu)
        tr += trial[(size_t)mu * n + mu];
    if (tr > 1e-10 * w->nelec || !isfinite(tr)) {
        rc = AIM_ERR_UNSUPPORTED;
        goto done;
    }
    for (int b = 0; b < 3; ++b) {
        double *db = D1 + (size_t)b * mm;
        for (int mu = 0; mu < n; ++mu)
            for (int nu = 0; nu < n; ++nu) {
                size_t p = (size_t)mu * n + nu;
                f1[p] = -ang[(size_t)b * mm + (size_t)mu * m + nu] / (2 * c_au);
                s1[p] = 0.0;
                for (int d = 0; d < 3; ++d) {
                    int u = (d + 1) * n + mu, v = (d + 1) * n + nu;
                    double gm = g[((size_t)b * 3 + d) * n + mu], gn = g[((size_t)b * 3 + d) * n + nu];
                    s1[p] += gm * S[(size_t)u * m + nu] - gn * S[(size_t)mu * m + v];
                    f1[p] += gm * F[(size_t)u * m + nu] - gn * F[(size_t)mu * m + v];
                    db[(size_t)u * m + nu] -= gm * w->dm1_ao[p];
                    db[(size_t)mu * m + v] += gn * w->dm1_ao[p];
                }
            }
        rc = aim_rsp_transform_mo(n, C, s1, response, trial);
        if (rc != AIM_OK)
            goto done;
        memcpy(s1, trial, nn * sizeof(double));
        for (int i = 0; i < no; ++i)
            for (int j = 0; j < no; ++j) {
                rc = aim_rsp_rotation_density(n, m, C, j, i, -0.5 * occ * s1[(size_t)j * n + i], db);
                if (rc != AIM_OK) goto done;
            }
        if (!single) {
            rc = aim_ints_jk(ctx, ext_i, 1, db, 0.0, NULL, K, NULL);
            if (rc != AIM_OK)
                goto done;
            for (int mu = 0; mu < n && rc == AIM_OK; ++mu)
                rc = aim_daxpy(n, -0.5, K + (size_t)mu * m, f1 + (size_t)mu * n);
            if (rc != AIM_OK)
                goto done;
        }
        rc = aim_rsp_transform_mo(n, C, f1, response, trial);
        if (rc != AIM_OK)
            goto done;
        memcpy(f1, trial, nn * sizeof(double));
        for (int i = 0; i < no; ++i)
            for (int a = no; a < n; ++a) {
                size_t row = (size_t)i * nv + a - no;
                rhs[3u * row + b] = eps[i] * s1[(size_t)a * n + i] - f1[(size_t)a * n + i];
            }
    }
    for (int j = 0; j < no; ++j)
        for (int p = no; p < n; ++p) {
            size_t col = (size_t)j * nv + p - no;
            A[col * nr + col] = eps[p] - eps[j];
            if (!single) {
                memset(trial, 0, nn * sizeof(double));
                rc = aim_rsp_rotation_density(n, n, C, p, j, occ, trial);
                if (rc != AIM_OK) goto done;
                rc = aim_ints_jk(ctx, base_i, 1, trial, 0.0, NULL, response, NULL);
                if (rc != AIM_OK)
                    goto done;
                rc = aim_rsp_transform_mo(n, C, response, trial, response);
                if (rc != AIM_OK)
                    goto done;
                for (int i = 0; i < no; ++i)
                    for (int a = no; a < n; ++a) {
                        size_t row = (size_t)i * nv + a - no;
                        A[row * nr + col] -= 0.5 * response[(size_t)a * n + i];
                    }
            }
        }
    *min_curvature = NAN;
    *n_negative = 0;
    if (nrot) {
        /* The linear response of a stationary real RHF determinant also
         * exists on unstable branches. Keep the signs of its curvatures. */
        double *eval = malloc(nr * sizeof(double)), *modes = malloc(nr * nr * sizeof(double));
        if (!eval || !modes)
            rc = AIM_ERR_NOMEM;
        else
            rc = aim_dsyev(nrot, A, eval, modes);
        if (rc == AIM_OK) {
            double scale = fmax(fabs(eval[0]), fabs(eval[nrot - 1]));
            *min_curvature = eval[0];
            for (int k = 0; k < nrot && rc == AIM_OK; ++k) {
                if (!(fabs(eval[k]) > AIM_RSP_NULL_MODE_RATIO * scale)) {
                    rc = AIM_ERR_PRECISION;
                    break;
                }
                if (eval[k] < 0.0)
                    ++*n_negative;
            }
            if (rc == AIM_OK)
                rc = aim_dgemm(1, 0, nrot, 3, nrot, 1.0, modes, rhs, 0.0, X);
            for (int k = 0; k < nrot && rc == AIM_OK; ++k)
                rc = aim_dscal(3, 1.0 / eval[k], X + 3u * (size_t)k);
            if (rc == AIM_OK)
                rc = aim_dgemm(0, 0, nrot, 3, nrot, 1.0, modes, X, 0.0, rhs);
        }
        free(eval);
        free(modes);
        if (rc != AIM_OK)
            goto done;
    }
    const int qi[3][3] = {{0, 1, 2}, {1, 3, 4}, {2, 4, 5}};
    double q_expect[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    for (int q = 0; q < 6 && rc == AIM_OK; ++q)
        rc = aim_ddot((int32_t)nn, w->dm1_ao, q2 + (size_t)q * nn, &q_expect[q]);
    if (rc != AIM_OK)
        goto done;
    for (int b = 0; b < 3; ++b) {
        double *db = D1 + (size_t)b * mm;
        for (int i = 0; i < no; ++i)
            for (int a = no; a < n; ++a) {
                rc = aim_rsp_rotation_density(n, m, C, a, i,
                                              occ * rhs[3u * ((size_t)i * nv + a - no) + b], db);
                if (rc != AIM_OK) goto done;
            }
        for (int a = 0; a < 3; ++a) {
            double v = 0.0;
            rc = aim_ddot((int32_t)mm, db, ang + (size_t)a * mm, &v);
            if (rc != AIM_OK) goto done;
            v /= (2 * c_au);
            double r2_expect = q_expect[0] + q_expect[3] + q_expect[5];
            double dia = -((a == b ? r2_expect : 0.0) - q_expect[qi[a][b]]) /
                         (4 * c_au * c_au);
            v += dia;
            chi[3 * a + b] = v;
        }
    }
    rc = AIM_OK;
done:
    free(S);
    free(F);
    free(V);
    free(D);
    free(J);
    free(K);
    free(ang);
    free(q2);
    free(g);
    free(F0);
    free(S0);
    free(C);
    free(eps);
    free(s1);
    free(f1);
    free(trial);
    free(response);
    free(A);
    free(rhs);
    free(X);
    aim_ints_destroy(base_i);
    aim_ints_destroy(ext_i);
    return rc;
}

/* ---- the static magnetic response of a correlated state (CONVENTIONS.md, Section 9, Magnetic coupled-perturbed state-averaged GASSCF): its attached first-order density, the Hamiltonian family ---- */
void aim_mag_response_destroy(aim_mag_response *r)
{
    if (!r) return;
    free(r->D1);
    free(r->D0);
    free(r);
}

void aim_rsp_center_of_charge_wfn(const aim_wfn *wfn, double coc[3])
{
    aim_rsp_center_of_charge(wfn, coc);
}

void aim_london_family_destroy(aim_london_family *f)
{
    if (!f) return;
    free(f->S0); free(f->h0); free(f->g0);
    for (int b = 0; b < 3; ++b) { free(f->s[b]); free(f->t[b]); free(f->G[b]); }
    free(f->kvec); free(f->ang); free(f->ang_m); free(f->d1); free(f->q2);
    memset(f, 0, sizeof(*f));
}

typedef struct aim_london_G_job {
    aim_london_family *f;
    const double *E;
    int32_t n;
    int32_t m;
} aim_london_G_job;

static void aim_london_G_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    const aim_london_G_job *job = arg;
    aim_london_family *f = job->f;
    const double *E = job->E;
    const int32_t n = job->n, m = job->m;
    for (int b = 0; b < 3; ++b) {
        const double *kbase = f->kvec + (size_t)b * 3u * (size_t)n;
        double *Gb = f->G[b];
        for (aim_int ai = begin; ai < end; ++ai) {
            const int32_t a = (int32_t)ai;
            for (int32_t bb = 0; bb < n; ++bb)
                for (int32_t c = 0; c < n; ++c)
                    for (int32_t d = 0; d < n; ++d) {
                        double v = 0.0;
                        for (int x = 0; x < 3; ++x) {
                            const double *kx = kbase + (size_t)x * (size_t)n;
                            const size_t ea = (size_t)(x + 1) * (size_t)n + (size_t)a, eb = (size_t)(x + 1) * (size_t)n + (size_t)bb;
                            const size_t ec = (size_t)(x + 1) * (size_t)n + (size_t)c, ed = (size_t)(x + 1) * (size_t)n + (size_t)d;
                            v += -kx[a] * E[((ea * (size_t)m + (size_t)bb) * (size_t)m + (size_t)c) * (size_t)m + (size_t)d]
                                 + kx[bb] * E[(((size_t)a * (size_t)m + eb) * (size_t)m + (size_t)c) * (size_t)m + (size_t)d]
                                 - kx[c] * E[(((size_t)a * (size_t)m + (size_t)bb) * (size_t)m + ec) * (size_t)m + (size_t)d]
                                 + kx[d] * E[(((size_t)a * (size_t)m + (size_t)bb) * (size_t)m + (size_t)c) * (size_t)m + ed];
                        }
                        Gb[(((size_t)a * (size_t)n + (size_t)bb) * (size_t)n + (size_t)c) * (size_t)n + (size_t)d] = v;
                    }
        }
    }
}

/* The Hamiltonian family of a uniform magnetic field, for correlated states (CONVENTIONS.md, Section 9, Magnetic coupled-perturbed state-averaged GASSCF (a)).
 * The same extended basis, the same dropped-phase London convention and the same angular-momentum integrals as
 * aim_rsp_london_cphf, but as dense tensors in the AO basis of w, so that a correlated state can be transformed to its own
 * orbitals. With k^b(mu) = (R_mu - O) x e_b / 2 and eta_{d,mu} = (r - R_mu)_d chi_mu the phase factor of every function is
 * exp(i b k^b(mu).(r - R_mu)), whose first-order part is i b sum_d k^b_d(mu) eta_{d,mu}. Hence (bra slots conjugate):
 *   s_{mu nu} = sum_d [ k_d(nu) <chi_mu|eta_{d,nu}> - k_d(mu) <eta_{d,mu}|chi_nu> ]
 *   t_{mu nu} = the same with h = T + V, minus <chi_mu| ((r - O) x grad)_b |chi_nu> / 2
 *   G_{mu nu rho sigma} = sum_d [ -k(mu) (eta_mu nu|rho sigma) + k(nu) (mu eta_nu|rho sigma)
 *                                 -k(rho) (mu nu|eta_rho sigma) + k(sigma) (mu nu|rho eta_sigma) ].
 * Two origins are kept distinct: origin (gauge origin O) for London phases and Zeeman term, and moment_origin for the
 * current-moment magnetizability (R_charge for london=1, O for london=0). */
int32_t aim_london_family_build(
    aim_ctx *ctx, const aim_wfn *w, const double origin[3], const double moment_origin[3], int london, size_t max_bytes,
    aim_london_family *f)
{
    if (!f) return AIM_ERR_ARG;
    memset(f, 0, sizeof(*f));
    if (!ctx || !w || !origin || !moment_origin || w->nao <= 0 || w->nao > (INT32_MAX - 1) / 4) return AIM_ERR_ARG;
    const int32_t n = w->nao, m = london ? 4 * n : n;
    const size_t nn = (size_t)n * (size_t)n, mm = (size_t)m * (size_t)m;
    if (nn > SIZE_MAX / nn || mm > SIZE_MAX / mm || nn * nn > SIZE_MAX / (13u * sizeof(double)) ||
        mm * mm > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    const size_t n4 = nn * nn, m4 = mm * mm;
    const size_t total_bytes = m4 * sizeof(double) + 13u * n4 * sizeof(double);
    if (total_bytes > max_bytes) {
        aim_error_detail_set("london_family_memory: the dense integral working footprint of %d extended functions (%d AO) needs %.0f MiB, "
                             "the limit is %.0f MiB", (int)m, (int)n, (double)total_bytes / 1048576.0,
                             (double)max_bytes / 1048576.0);
        return AIM_ERR_RANGE;
    }
    f->n = n; f->m = m; f->london = london ? 1 : 0;
    for (int d = 0; d < 3; ++d) { f->origin[d] = origin[d]; f->moment_origin[d] = moment_origin[d]; }
    f->c_au = aim_wfn_c_au(w);
    aim_wfn ext;
    memset(&ext, 0, sizeof(ext));
    const aim_wfn *e = w;
    int32_t rc = AIM_OK;
    if (london) {
        rc = aim_rsp_london_basis(w, &ext);
        if (rc != AIM_OK) { free(ext.terms); free(ext.ao_term_off); return rc; }
        e = &ext;
    }
    double *S = malloc(mm * sizeof(double)), *T = malloc(mm * sizeof(double)), *V = malloc(mm * sizeof(double));
    double *E = malloc(m4 * sizeof(double));
    aim_ints *ints = NULL;
    f->S0 = calloc(nn, sizeof(double)); f->h0 = calloc(nn, sizeof(double)); f->g0 = calloc(n4, sizeof(double));
    f->kvec = calloc(9u * (size_t)n, sizeof(double));
    f->ang = calloc(3u * mm, sizeof(double)); f->ang_m = calloc(3u * mm, sizeof(double));
    f->d1 = calloc(3u * nn, sizeof(double)); f->q2 = calloc(6u * nn, sizeof(double));
    for (int b = 0; b < 3; ++b) {
        f->s[b] = calloc(nn, sizeof(double)); f->t[b] = calloc(nn, sizeof(double)); f->G[b] = calloc(n4, sizeof(double));
    }
    int ok = S && T && V && E && f->S0 && f->h0 && f->g0 && f->kvec && f->ang && f->ang_m && f->d1 && f->q2;
    for (int b = 0; b < 3; ++b) ok = ok && f->s[b] && f->t[b] && f->G[b];
    if (!ok) { rc = AIM_ERR_NOMEM; goto done; }
    rc = aim_md_int1e(e, S, T, V);
    if (rc == AIM_OK) rc = aim_md_int1e_momentum(e, origin, NULL, f->ang);
    if (rc == AIM_OK) rc = aim_md_int1e_momentum(e, moment_origin, NULL, f->ang_m);
    if (rc == AIM_OK) rc = aim_md_int1e_multipole(w, moment_origin, 2, f->d1, f->q2);
    if (rc != AIM_OK) goto done;
    ints = aim_ints_create(e);
    if (!ints) { rc = AIM_ERR_NOMEM; goto done; }
    rc = aim_ints_eri_dense(ctx, ints, 0.0, E, NULL);
    if (rc != AIM_OK) goto done;
    for (int32_t mu = 0; mu < n; ++mu) {
        const double *R = w->terms[w->ao_term_off[mu]].center;
        for (int b = 0; b < 3; ++b)
            for (int d = 0; d < 3; ++d) {
                /* (R - O) x e_b, component d: eps_{d j b} (R - O)_j */
                const int j = (d + 1) % 3, l = (d + 2) % 3;
                double comp = 0.0;
                if (b == l) comp = (R[j] - origin[j]);          /* eps_{d j l} with e_b along l */
                else if (b == j) comp = -(R[l] - origin[l]);
                f->kvec[((size_t)b * 3u + (size_t)d) * (size_t)n + (size_t)mu] = london ? 0.5 * comp : 0.0;
            }
    }
    for (int32_t mu = 0; mu < n; ++mu)
        for (int32_t nu = 0; nu < n; ++nu) {
            f->S0[(size_t)mu * (size_t)n + (size_t)nu] = S[(size_t)mu * (size_t)m + (size_t)nu];
            f->h0[(size_t)mu * (size_t)n + (size_t)nu] = T[(size_t)mu * (size_t)m + (size_t)nu] + V[(size_t)mu * (size_t)m + (size_t)nu];
        }
    for (int32_t a = 0; a < n; ++a)
        for (int32_t b = 0; b < n; ++b)
            for (int32_t c = 0; c < n; ++c)
                for (int32_t d = 0; d < n; ++d)
                    f->g0[(((size_t)a * (size_t)n + (size_t)b) * (size_t)n + (size_t)c) * (size_t)n + (size_t)d] =
                        E[(((size_t)a * (size_t)m + (size_t)b) * (size_t)m + (size_t)c) * (size_t)m + (size_t)d];
    for (int b = 0; b < 3; ++b) {
        for (int32_t mu = 0; mu < n; ++mu)
            for (int32_t nu = 0; nu < n; ++nu) {
                double sv = 0.0, tv = -0.5 * f->ang[(size_t)b * mm + (size_t)mu * (size_t)m + (size_t)nu];
                if (london)
                    for (int d = 0; d < 3; ++d) {
                        const double km = f->kvec[((size_t)b * 3u + (size_t)d) * (size_t)n + (size_t)mu];
                        const double kn = f->kvec[((size_t)b * 3u + (size_t)d) * (size_t)n + (size_t)nu];
                        const size_t u = (size_t)(d + 1) * (size_t)n + (size_t)mu, v = (size_t)(d + 1) * (size_t)n + (size_t)nu;
                        sv += kn * S[(size_t)mu * (size_t)m + v] - km * S[u * (size_t)m + (size_t)nu];
                        tv += kn * (T[(size_t)mu * (size_t)m + v] + V[(size_t)mu * (size_t)m + v]) -
                              km * (T[u * (size_t)m + (size_t)nu] + V[u * (size_t)m + (size_t)nu]);
                    }
                f->s[b][(size_t)mu * (size_t)n + (size_t)nu] = sv;
                f->t[b][(size_t)mu * (size_t)n + (size_t)nu] = tv;
            }
    }
    if (london && n > 0) {
        aim_london_G_job gjob = {f, E, n, m};
        aim_parallel_for(ctx, (aim_int)n, aim_london_G_worker, &gjob);
    }
done:
    aim_ints_destroy(ints);
    free(S); free(T); free(V); free(E);
    free(ext.terms); free(ext.ao_term_off);
    if (rc != AIM_OK) aim_london_family_destroy(f);
    return rc;
}

void aim_london_chi(const aim_london_family *f, const double *D1, const double *dm1_ao, double chi[9])
{
    const size_t nn = (size_t)f->n * (size_t)f->n, mm = (size_t)f->m * (size_t)f->m;
    const double c = f->c_au;
    const int qi[3][3] = {{0, 1, 2}, {1, 3, 4}, {2, 4, 5}};
    double q_expect[6], d_expect[3], shift[3];
    for (int q = 0; q < 6; ++q) {
        double v = 0.0;
        for (size_t i = 0; i < nn; ++i) v += dm1_ao[i] * f->q2[(size_t)q * nn + i];
        q_expect[q] = v;
    }
    for (int d = 0; d < 3; ++d) {
        double v = 0.0;
        for (size_t i = 0; i < nn; ++i) v += dm1_ao[i] * f->d1[(size_t)d * nn + i];
        d_expect[d] = v;
        shift[d] = f->moment_origin[d] - f->origin[d];
    }
    const double r2 = q_expect[0] + q_expect[3] + q_expect[5];
    const double s_dot_d = shift[0] * d_expect[0] + shift[1] * d_expect[1] + shift[2] * d_expect[2];
    for (int b = 0; b < 3; ++b)
        for (int a = 0; a < 3; ++a) {
            double v = 0.0;
            const double *db = D1 + (size_t)b * mm, *la = f->ang_m + (size_t)a * mm;
            for (size_t i = 0; i < mm; ++i) v += db[i] * la[i];
            v /= (2.0 * c);
            v += -((a == b ? r2 + s_dot_d : 0.0) - (q_expect[qi[a][b]] + shift[a] * d_expect[b])) / (4.0 * c * c);
            chi[3 * a + b] = v;
        }
}

/* The coupled-perturbed Hartree-Fock first-order density of a determinant in the basis of w itself (no centered view), for
 * tests and for the comparison of the correlated engine with it: D1[3][m][m] with m = 4 nao, chi[9]. */
int32_t aim_rsp_hf_london_response(aim_ctx *ctx, const aim_wfn *w, const double origin[3], double *D1, double chi[9],
                                   double *min_curvature, int32_t *n_negative)
{
    if (!ctx || !w || !origin || !D1 || !chi) return AIM_ERR_ARG;
    aim_wfn ext;
    memset(&ext, 0, sizeof(ext));
    int32_t rc = aim_rsp_london_basis(w, &ext);
    if (rc == AIM_OK) {
        double min_c = NAN;
        int32_t neg = 0;
        const size_t mm = (size_t)ext.nao * (size_t)ext.nao;
        memset(D1, 0, 3u * mm * sizeof(double));
        rc = aim_rsp_london_cphf(ctx, w, &ext, origin, D1, chi, min_curvature ? min_curvature : &min_c, n_negative ? n_negative : &neg);
    }
    free(ext.terms); free(ext.ao_term_off);
    return rc;
}

static int aim_rsp_raw_primitive_basis(const aim_wfn *wfn)
{
    if (!wfn || wfn->nao <= 0 || !wfn->ao_term_off || !wfn->terms) return 0;
    for (int32_t ao = 0; ao < wfn->nao; ++ao) {
        if (wfn->ao_term_off[ao + 1] - wfn->ao_term_off[ao] != 1 ||
            wfn->terms[wfn->ao_term_off[ao]].weight != 1.0) return 0;
    }
    return 1;
}

static int aim_rsp_same_primitive(const aim_prim_term *a, const aim_prim_term *b)
{
    return a->center[0] == b->center[0] && a->center[1] == b->center[1] &&
           a->center[2] == b->center[2] && a->alpha == b->alpha &&
           a->exp_xyz[0] == b->exp_xyz[0] && a->exp_xyz[1] == b->exp_xyz[1] &&
           a->exp_xyz[2] == b->exp_xyz[2];
}

static uint64_t aim_rsp_primitive_hash(const aim_prim_term *term)
{
    uint64_t hash = UINT64_C(1469598103934665603);
    for (int d = 0; d < 4; ++d) {
        double value = d < 3 ? term->center[d] : term->alpha;
        uint64_t bits = 0;
        if (value != 0.0) memcpy(&bits, &value, sizeof(bits));
        hash ^= bits;
        hash *= UINT64_C(1099511628211);
        hash ^= hash >> 32;
    }
    for (int d = 0; d < 3; ++d) {
        hash ^= (uint32_t)term->exp_xyz[d];
        hash *= UINT64_C(1099511628211);
        hash ^= hash >> 32;
    }
    return hash;
}

AIM_INTERNAL int32_t aim_rsp_recontract_wfx_basis_ext(
    const aim_wfn *source, int allow_open_shell, aim_wfn **owned_out, const aim_wfn **basis_out)
{
    if (!source || !owned_out || !basis_out) return AIM_ERR_ARG;
    *owned_out = NULL;
    *basis_out = source;
    if (!aim_rsp_raw_primitive_basis(source)) return AIM_OK;
    if (source->wfx_basis_archive_missing) return AIM_ERR_UNSUPPORTED;
    if (source->n_basis_shells <= 0 || source->n_basis_shell_primitives <= 0)
        return AIM_OK; /* An in-memory raw-primitive handle already defines its literal basis. */
    int source_single = fabs(source->nelec - 1.0) < 1e-6;
    if (source->wfx_is_spinor || source->n_edf || source->mo_C_im || (source->no_exchange && allow_open_shell != 2) ||
        source->n_freq1 || source->n_freq2 || source->nuclear_vel ||
        source->em_n_pulse_modes || source->em_has_vec_potential ||
        source->em_london_giao || source->em_has_gauge_origin || source->has_ext_field_frame ||
        source->ext_efield[0] != 0.0 || source->ext_efield[1] != 0.0 || source->ext_efield[2] != 0.0 ||
        source->ext_bfield[0] != 0.0 || source->ext_bfield[1] != 0.0 || source->ext_bfield[2] != 0.0)
        return AIM_ERR_UNSUPPORTED;
    if (!allow_open_shell) {
        if ((source->n_xc_modes &&
             !((source_single && aim_rsp_exact_one_electron_cumulant(source)) ||
               (!source_single && aim_rsp_exact_rhf_determinant_exchange(source)))) ||
            !aim_rsp_spin_labels_supported(source, source_single))
            return AIM_ERR_UNSUPPORTED;
    } else {
        if (source->n_xc_modes &&
            !((source_single && aim_rsp_exact_one_electron_cumulant(source)) ||
              (source->xc_tier == AIM_XC_HF_EXCHANGE && source->xc_is_det_exchange == 1) ||
              (source->xc_tier == AIM_XC_EXACT_2RDM && !source->pair_unavailable)))
            return AIM_ERR_UNSUPPORTED;
        if (!source->no_occ) return AIM_ERR_UNSUPPORTED;
        for (int32_t i = 0; i < source->n_no; ++i) {
            double occ = source->no_occ[i];
            /* allow_open_shell == 2: the natural orbitals of a correlated state whose first-order density is attached to it
             * (aim_mag_response); only the one-electron density is re-expressed, so fractional occupations are fine */
            if (source->xc_tier == AIM_XC_EXACT_2RDM || allow_open_shell == 2) {
                if (occ < -1e-6 || occ > 2.0 + 1e-6) return AIM_ERR_UNSUPPORTED;
            } else {
                if (fabs(occ) > 1e-6 && fabs(occ - 1.0) > 1e-6 && fabs(occ - 2.0) > 1e-6)
                    return AIM_ERR_UNSUPPORTED;
            }
        }
    }

    aim_wfn_basis_shells shells;
    if (aim_wfn_get_basis_shells(source, &shells) != AIM_OK ||
        shells.n_shells <= 0 || shells.n_primitives <= 0 || !shells.center_index ||
        !shells.angular_momentum || !shells.is_cartesian || !shells.coefficients_are_normalized ||
        !shells.primitive_offsets || !shells.exponents || !shells.contraction_coefficients)
        return AIM_ERR_UNSUPPORTED;
    int32_t cart, normalized, nao;
    int32_t convention_rc = aim_wfn_basis_constructor_convention(&shells, &cart, &normalized, &nao);
    if (convention_rc != AIM_OK) return convention_rc;
    for (int32_t i = 0; i < shells.n_shells; ++i) {
        if (shells.primitive_offsets[i] < 0 || shells.primitive_offsets[i + 1] <= shells.primitive_offsets[i])
            return AIM_ERR_UNSUPPORTED;
    }
    int32_t nraw = source->nao, nmo = source->n_no;
    if (nao <= 0 || nraw <= 0 || nmo <= 0 || !source->no_C || !source->no_occ || !source->dm1_ao ||
        (uint64_t)nraw * (uint64_t)nao > SIZE_MAX / sizeof(double) ||
        (uint64_t)nao * (uint64_t)nao > SIZE_MAX / sizeof(double) ||
        (uint64_t)nmo * (uint64_t)nao > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;

    int32_t status = AIM_ERR_NOMEM;
    int32_t *shell_nprim = malloc((size_t)shells.n_shells * sizeof(*shell_nprim));
    double *dummy_coeff = calloc((size_t)nao, sizeof(*dummy_coeff));
    double dummy_occ = 0.0;
    aim_wfn *template = NULL, *recontracted = NULL;
    int32_t *raw_slot = NULL;
    double *map = NULL, *scale = NULL, *gram = NULL, *eval = NULL, *evec = NULL;
    double *rhs = NULL, *mode = NULL, *coeff = NULL;
    if (!shell_nprim || !dummy_coeff) goto done;
    for (int32_t i = 0; i < shells.n_shells; ++i)
        shell_nprim[i] = shells.primitive_offsets[i + 1] - shells.primitive_offsets[i];
    template = aim_wfn_create_gto(source->n_atoms, source->atomic_Z, source->atom_xyz,
                                  shells.n_shells, shells.center_index, shells.angular_momentum,
                                  shell_nprim, shells.exponents, shells.contraction_coefficients,
                                  cart, normalized, 1, &dummy_occ, dummy_coeff);
    if (!template) goto done;
    if (template->nao != nao || !template->ao_term_off || !template->terms) {
        status = AIM_ERR_UNSUPPORTED;
        goto done;
    }

    size_t hash_cap = 8u;
    if ((size_t)nraw > SIZE_MAX / 2u) { status = AIM_ERR_RANGE; goto done; }
    while (hash_cap < 2u * (size_t)nraw) {
        if (hash_cap > SIZE_MAX / 2u) { status = AIM_ERR_RANGE; goto done; }
        hash_cap *= 2u;
    }
    if (hash_cap > SIZE_MAX / sizeof(*raw_slot)) { status = AIM_ERR_RANGE; goto done; }
    raw_slot = malloc(hash_cap * sizeof(*raw_slot));
    if (!raw_slot) goto done;
    for (size_t i = 0; i < hash_cap; ++i) raw_slot[i] = -1;
    for (int32_t r = 0; r < nraw; ++r) {
        const aim_prim_term *term = &source->terms[source->ao_term_off[r]];
        size_t slot = (size_t)(aim_rsp_primitive_hash(term) & (uint64_t)(hash_cap - 1u));
        while (raw_slot[slot] >= 0) {
            if (aim_rsp_same_primitive(term, &source->terms[source->ao_term_off[raw_slot[slot]]])) {
                status = AIM_ERR_UNSUPPORTED; /* Duplicate raw keys make the source-to-shell map ambiguous. */
                goto done;
            }
            slot = (slot + 1u) & (hash_cap - 1u);
        }
        raw_slot[slot] = r;
    }

    /* WFX stores one primitive row per raw AO.  Build the exact linear map
     * from each archived shell AO to those rows using identical Gaussian
     * keys, then solve and verify the complete MO vectors below. */
    map = calloc((size_t)nraw * (size_t)nao, sizeof(*map));
    scale = calloc((size_t)nao, sizeof(*scale));
    gram = calloc((size_t)nao * (size_t)nao, sizeof(*gram));
    eval = calloc((size_t)nao, sizeof(*eval));
    evec = calloc((size_t)nao * (size_t)nao, sizeof(*evec));
    rhs = calloc((size_t)nao, sizeof(*rhs));
    mode = calloc((size_t)nao, sizeof(*mode));
    coeff = calloc((size_t)nmo * (size_t)nao, sizeof(*coeff));
    if (!map || !scale || !gram || !eval || !evec || !rhs || !mode || !coeff) goto done;
    for (int32_t ao = 0; ao < nao; ++ao) {
        for (int32_t t = template->ao_term_off[ao]; t < template->ao_term_off[ao + 1]; ++t) {
            const aim_prim_term *term = &template->terms[t];
            size_t slot = (size_t)(aim_rsp_primitive_hash(term) & (uint64_t)(hash_cap - 1u));
            while (raw_slot[slot] >= 0 &&
                   !aim_rsp_same_primitive(term, &source->terms[source->ao_term_off[raw_slot[slot]]]))
                slot = (slot + 1u) & (hash_cap - 1u);
            if (raw_slot[slot] < 0) { status = AIM_ERR_UNSUPPORTED; goto done; }
            size_t p = (size_t)raw_slot[slot] * (size_t)nao + (size_t)ao;
            map[p] += term->weight;
            if (!isfinite(map[p])) { status = AIM_ERR_RANGE; goto done; }
        }
    }

    for (int32_t i = 0; i < nao; ++i) {
        double norm2 = 0.0;
        for (int32_t r = 0; r < nraw; ++r) {
            double value = map[(size_t)r * (size_t)nao + (size_t)i];
            norm2 += value * value;
        }
        scale[i] = sqrt(norm2);
        if (!(scale[i] > 0.0) || !isfinite(scale[i])) { status = AIM_ERR_UNSUPPORTED; goto done; }
    }
    for (int32_t i = 0; i < nao; ++i)
        for (int32_t j = 0; j <= i; ++j) {
            double value = 0.0;
            for (int32_t r = 0; r < nraw; ++r)
                value += (map[(size_t)r * (size_t)nao + (size_t)i] / scale[i]) *
                         (map[(size_t)r * (size_t)nao + (size_t)j] / scale[j]);
            gram[(size_t)i * (size_t)nao + (size_t)j] = value;
            gram[(size_t)j * (size_t)nao + (size_t)i] = value;
        }
    status = aim_dsyev(nao, gram, eval, evec);
    if (status != AIM_OK) goto done;
    if (!(eval[nao - 1] > 0.0) || !(eval[0] > 1e-12 * eval[nao - 1])) {
        status = AIM_ERR_UNSUPPORTED; /* Rank-deficient or numerically ambiguous shell archive. */
        goto done;
    }

    for (int32_t mo = 0; mo < nmo; ++mo) {
        double target_max = 0.0, residual_max = 0.0;
        for (int32_t i = 0; i < nao; ++i) {
            double value = 0.0;
            for (int32_t r = 0; r < nraw; ++r)
                value += (map[(size_t)r * (size_t)nao + (size_t)i] / scale[i]) *
                         source->no_C[(size_t)mo * (size_t)nraw + (size_t)r];
            rhs[i] = value;
            mode[i] = 0.0;
        }
        for (int32_t k = 0; k < nao; ++k) {
            double projection = 0.0;
            for (int32_t i = 0; i < nao; ++i)
                projection += evec[(size_t)i * (size_t)nao + (size_t)k] * rhs[i];
            double factor = projection / eval[k];
            for (int32_t i = 0; i < nao; ++i)
                mode[i] += evec[(size_t)i * (size_t)nao + (size_t)k] * factor;
        }
        for (int32_t i = 0; i < nao; ++i)
            coeff[(size_t)mo * (size_t)nao + (size_t)i] = mode[i] / scale[i];
        for (int32_t r = 0; r < nraw; ++r) {
            double predicted = 0.0;
            for (int32_t i = 0; i < nao; ++i)
                predicted += map[(size_t)r * (size_t)nao + (size_t)i] *
                             coeff[(size_t)mo * (size_t)nao + (size_t)i];
            double target = source->no_C[(size_t)mo * (size_t)nraw + (size_t)r];
            if (fabs(target) > target_max) target_max = fabs(target);
            if (fabs(predicted - target) > residual_max) residual_max = fabs(predicted - target);
        }
        if (residual_max > 4096.0 * DBL_EPSILON + 1e-10 * target_max) {
            status = AIM_ERR_UNSUPPORTED; /* The archived contracted shells do not span this orbital. */
            goto done;
        }
    }
    /* Preserve the imported unrolled density as authoritative metadata.  It
     * must agree with the density represented by the re-contracted orbitals
     * before the temporary native-AO response handle is used. */
    double density_scale = 0.0, density_residual = 0.0;
    for (int32_t r = 0; r < nraw; ++r) {
        for (int32_t s = 0; s < nraw; ++s) {
            double expected = 0.0;
            for (int32_t mo = 0; mo < nmo; ++mo)
                expected += source->no_occ[mo] *
                            source->no_C[(size_t)mo * (size_t)nraw + (size_t)r] *
                            source->no_C[(size_t)mo * (size_t)nraw + (size_t)s];
            double imported = source->dm1_ao[(size_t)r * (size_t)nraw + (size_t)s];
            if (!isfinite(expected) || !isfinite(imported)) { status = AIM_ERR_UNSUPPORTED; goto done; }
            if (fabs(imported) > density_scale) density_scale = fabs(imported);
            if (fabs(expected - imported) > density_residual) density_residual = fabs(expected - imported);
        }
    }
    if (density_residual > 4096.0 * DBL_EPSILON + 1e-10 * fmax(1.0, density_scale)) {
        status = AIM_ERR_UNSUPPORTED;
        goto done;
    }
    recontracted = aim_wfn_create_gto(source->n_atoms, source->atomic_Z, source->atom_xyz,
                                      shells.n_shells, shells.center_index, shells.angular_momentum,
                                      shell_nprim, shells.exponents, shells.contraction_coefficients,
                                      cart, normalized, nmo, source->no_occ, coeff);
    if (!recontracted) { status = AIM_ERR_UNSUPPORTED; goto done; }
    status = aim_wfn_set_basis_shells(recontracted, &shells);
    if (status != AIM_OK) goto done;
    if (fabs(recontracted->nelec - source->nelec) > 1e-10 * fmax(1.0, source->nelec)) {
        status = AIM_ERR_UNSUPPORTED;
        goto done;
    }
    if (allow_open_shell && source->no_spin) {
        recontracted->no_spin = (uint8_t *)malloc((size_t)nmo * sizeof(uint8_t));
        if (!recontracted->no_spin) { status = AIM_ERR_NOMEM; goto done; }
        memcpy(recontracted->no_spin, source->no_spin, (size_t)nmo * sizeof(uint8_t));
    }
    if (allow_open_shell && !source->pair_unavailable && source->xc_tier != AIM_XC_EXACT_2RDM) {
        int32_t xrc = (recontracted->nelec <= 1.0 + 1e-6)
            ? aim_wfn_set_1e_exact_cumulant(recontracted)
            : aim_wfn_set_rhf_exchange_cumulant(recontracted);
        if (xrc != AIM_OK) { status = xrc; goto done; }
    }
    if (allow_open_shell && source->has_spin_1rdm && source->dm_spin_ao) {
        size_t nn_sh = (size_t)nao * (size_t)nao;
        double *half_proj = calloc((size_t)nraw * (size_t)nao, sizeof(double));
        double *spin_sh = calloc(nn_sh, sizeof(double));
        if (!half_proj || !spin_sh) {
            free(half_proj); free(spin_sh);
            status = AIM_ERR_NOMEM;
            goto done;
        }
        /* Solve D_spin_raw = map * D_spin_shell * map^T column by column via (map^T map)^{-1} map^T */
        for (int32_t c = 0; c < nraw; ++c) {
            for (int32_t i = 0; i < nao; ++i) {
                double val = 0.0;
                for (int32_t r = 0; r < nraw; ++r) {
                    val += (map[(size_t)r * (size_t)nao + (size_t)i] / scale[i]) *
                           source->dm_spin_ao[(size_t)r * (size_t)nraw + (size_t)c];
                }
                rhs[i] = val;
                mode[i] = 0.0;
            }
            for (int32_t k = 0; k < nao; ++k) {
                double proj = 0.0;
                for (int32_t i = 0; i < nao; ++i) proj += evec[(size_t)i * (size_t)nao + (size_t)k] * rhs[i];
                double fac = proj / eval[k];
                for (int32_t i = 0; i < nao; ++i) mode[i] += evec[(size_t)i * (size_t)nao + (size_t)k] * fac;
            }
            for (int32_t i = 0; i < nao; ++i)
                half_proj[(size_t)c * (size_t)nao + (size_t)i] = mode[i] / scale[i];
        }
        for (int32_t j = 0; j < nao; ++j) {
            for (int32_t i = 0; i < nao; ++i) {
                double val = 0.0;
                for (int32_t c = 0; c < nraw; ++c) {
                    val += (map[(size_t)c * (size_t)nao + (size_t)i] / scale[i]) *
                           half_proj[(size_t)c * (size_t)nao + (size_t)j];
                }
                rhs[i] = val;
                mode[i] = 0.0;
            }
            for (int32_t k = 0; k < nao; ++k) {
                double proj = 0.0;
                for (int32_t i = 0; i < nao; ++i) proj += evec[(size_t)i * (size_t)nao + (size_t)k] * rhs[i];
                double fac = proj / eval[k];
                for (int32_t i = 0; i < nao; ++i) mode[i] += evec[(size_t)i * (size_t)nao + (size_t)k] * fac;
            }
            for (int32_t i = 0; i < nao; ++i)
                spin_sh[(size_t)i * (size_t)nao + (size_t)j] = mode[i] / scale[i];
        }
        for (int32_t i = 0; i < nao; ++i) {
            for (int32_t j = i + 1; j < nao; ++j) {
                double sym = 0.5 * (spin_sh[(size_t)i * (size_t)nao + (size_t)j] +
                                    spin_sh[(size_t)j * (size_t)nao + (size_t)i]);
                spin_sh[(size_t)i * (size_t)nao + (size_t)j] = sym;
                spin_sh[(size_t)j * (size_t)nao + (size_t)i] = sym;
            }
        }
        int32_t src_rc = aim_wfn_set_spin_1rdm(recontracted, source->spin_two_S, source->spin_s2, spin_sh);
        free(half_proj);
        free(spin_sh);
        if (src_rc != AIM_OK) { status = src_rc; goto done; }
    }
    recontracted->wfx_state = source->wfx_state;
    recontracted->wfx_density_kind = source->wfx_density_kind;
    recontracted->wfx_identity = source->wfx_identity;
    memcpy(recontracted->model, source->model, sizeof(recontracted->model));
    memcpy(recontracted->hamiltonian, source->hamiltonian, sizeof(recontracted->hamiltonian));
    if (source->nuclear_zeta) {
        status = aim_wfn_set_nuclear_gaussian_exponents(recontracted, source->nuclear_zeta);
        if (status != AIM_OK) goto done;
    }
    if (source->center_role) {
        free(recontracted->center_role);
        recontracted->center_role = (uint8_t *)malloc((size_t)source->n_atoms * sizeof(*recontracted->center_role));
        if (!recontracted->center_role) { status = AIM_ERR_NOMEM; goto done; }
        memcpy(recontracted->center_role, source->center_role,
               (size_t)source->n_atoms * sizeof(*recontracted->center_role));
    }
    recontracted->pair_unavailable = source->pair_unavailable;
    recontracted->c_light = source->c_light; /* the recontracted basis is the same state, with the same speed of light */
    *owned_out = recontracted;
    *basis_out = recontracted;
    recontracted = NULL;
    status = AIM_OK;
done:
    free(shell_nprim); free(dummy_coeff); free(raw_slot); free(map); free(scale); free(gram);
    free(eval); free(evec); free(rhs); free(mode); free(coeff);
    aim_wfn_destroy(template);
    aim_wfn_destroy(recontracted);
    return status;
}

static int32_t aim_rsp_recontract_wfx_response_basis(
    const aim_wfn *source, aim_wfn **owned_out, const aim_wfn **basis_out)
{
    return aim_rsp_recontract_wfx_basis_ext(source, 0, owned_out, basis_out);
}

/* Magnetic response contains near-nuclear Biot-Savart kernels. Evaluate it in
 * a temporary molecule-centered coordinate frame so a large common translation
 * does not subtract two large absolute coordinates at every grid point. The
 * copied WFN view retains the exact response state and all non-geometric data;
 * only nuclear and primitive centers move by one common origin. */
typedef struct aim_rsp_centered_wfn_view {
    aim_wfn view;
    double *atom_xyz;
    aim_prim_term *terms;
} aim_rsp_centered_wfn_view;

static void aim_rsp_centered_wfn_view_destroy(aim_rsp_centered_wfn_view *centered)
{
    if (!centered) return;
    free(centered->atom_xyz);
    free(centered->terms);
    memset(centered, 0, sizeof(*centered));
}

static int32_t aim_rsp_center_wfn_view(const aim_wfn *source, aim_rsp_centered_wfn_view *centered)
{
    if (!centered) return AIM_ERR_ARG;
    memset(centered, 0, sizeof(*centered));
    if (!source || source->n_atoms <= 0 || source->nao <= 0 || !source->atom_xyz ||
        !source->ao_term_off || !source->terms ||
        (size_t)source->n_atoms > SIZE_MAX / (3u * sizeof(double))) return AIM_ERR_ARG;
    const int32_t n_term = source->ao_term_off[source->nao];
    if (n_term <= 0 || (size_t)n_term > SIZE_MAX / sizeof(*centered->terms) ||
        !aim_all_finite(source->atom_xyz, 3u * (size_t)source->n_atoms)) return AIM_ERR_RANGE;
    for (int32_t ao = 0; ao < source->nao; ++ao) {
        const int32_t begin = source->ao_term_off[ao], end = source->ao_term_off[ao + 1];
        if (begin < 0 || end <= begin || end > n_term) return AIM_ERR_ARG;
    }
    const double anchor[3] = {
        source->atom_xyz[0], source->atom_xyz[1], source->atom_xyz[2]
    };
    centered->atom_xyz = (double *)malloc(3u * (size_t)source->n_atoms * sizeof(double));
    centered->terms = (aim_prim_term *)malloc((size_t)n_term * sizeof(*centered->terms));
    if (!centered->atom_xyz || !centered->terms) {
        aim_rsp_centered_wfn_view_destroy(centered);
        return AIM_ERR_NOMEM;
    }
    for (size_t p = 0; p < 3u * (size_t)source->n_atoms; ++p) {
        const double value = source->atom_xyz[p] - anchor[p % 3u];
        if (!isfinite(value)) {
            aim_rsp_centered_wfn_view_destroy(centered);
            return AIM_ERR_RANGE;
        }
        centered->atom_xyz[p] = value;
    }
    for (int32_t t = 0; t < n_term; ++t) {
        centered->terms[t] = source->terms[t];
        for (int d = 0; d < 3; ++d) {
            const double value = source->terms[t].center[d] - anchor[d];
            if (!isfinite(value)) {
                aim_rsp_centered_wfn_view_destroy(centered);
                return AIM_ERR_RANGE;
            }
            centered->terms[t].center[d] = value;
        }
    }
    centered->view = *source;
    centered->view.atom_xyz = centered->atom_xyz;
    centered->view.terms = centered->terms;
    /* Any jet grouping may contain absolute center boxes from the source. Force
     * the existing direct evaluator to rebuild its values from centered terms. */
    centered->view.jet_group_count = 0;
    centered->view.jet_group_rep = NULL;
    centered->view.jet_term_group = NULL;
    return AIM_OK;
}

#define AIM_MAG_GRID_BLOCK 256

typedef struct aim_mag_grid_block_job {
    const aim_wfn *ext;
    const aim_wfn *calculation_wfn;
    const aim_rsp_grid *grid;
    const double *D1;
    const double *gauge;
    const double *target_current;
    const int32_t *target_owned_shells;
    double c_au;
    int32_t nat;
    int32_t n;
    int32_t m;
    double *blk_chi_loc;
    double *blk_F_flux;
    double *blk_sig_mat;
    int32_t *blk_status;
} aim_mag_grid_block_job;

static void aim_mag_grid_block_worker(aim_int b_begin, aim_int b_end, int32_t tid, void *arg)
{
    (void)tid;
    aim_mag_grid_block_job *job = arg;
    const int32_t nat = job->nat, n = job->n, m = job->m;
    const size_t mm = (size_t)m * (size_t)m;
    const size_t nat9 = (size_t)nat * 9u, nat2 = (size_t)nat * (size_t)nat;
    const double c_au = job->c_au;
    const double inv_2c = 1.0 / (2.0 * c_au);
    const double *gauge = job->gauge;
    const aim_rsp_grid *grid = job->grid;
    double *ao_j = calloc(4u * (size_t)m, sizeof(double));
    if (!ao_j) {
        for (aim_int b = b_begin; b < b_end; ++b) job->blk_status[b] = AIM_ERR_NOMEM;
        return;
    }
    for (aim_int blk = b_begin; blk < b_end; ++blk) {
        const aim_int k_begin = blk * (aim_int)AIM_MAG_GRID_BLOCK;
        const aim_int k_end = (k_begin + (aim_int)AIM_MAG_GRID_BLOCK < grid->n_pts)
                              ? (k_begin + (aim_int)AIM_MAG_GRID_BLOCK) : grid->n_pts;
        double *chi_loc = job->blk_chi_loc + (size_t)blk * nat9;
        double *F_flux = job->blk_F_flux + (size_t)blk * nat9;
        double *sig_mat = job->blk_sig_mat + (size_t)blk * nat2;
        int32_t brc = AIM_OK;
        for (aim_int k = k_begin; k < k_end; ++k) {
            const double weight = grid->pts_w[k];
            if (weight == 0.0) continue;
            const double *pt = grid->pts_xyz + 3 * k;
            const int32_t a = grid->pts_owner[k];
            brc = aim_eval_ao_jet(job->ext, pt, 1, ao_j);
            if (brc != AIM_OK) break;

            /* Electric current response in the augmented real AO representation.
             * D1 already includes both London phases and coupled orbital rotations. */
            double J[9] = {0.0}, rho = 0.0;
            for (int mu = 0; mu < m; ++mu) {
                if (ao_j[mu] == 0.0) continue;
                const int nket = mu < n ? m : n;
                for (int nu = 0; nu < nket; ++nu) {
                    if (mu < n && nu < n)
                        rho += ao_j[mu] * ao_j[nu] * job->calculation_wfn->dm1_ao[(size_t)mu * (size_t)n + (size_t)nu];
                    for (int bb = 0; bb < 3; ++bb) {
                        const double v = weight * ao_j[mu] * job->D1[(size_t)bb * mm + (size_t)mu * (size_t)m + (size_t)nu];
                        for (int d = 0; d < 3; ++d) J[3 * d + bb] += v * ao_j[(size_t)(d + 1) * (size_t)m + (size_t)nu];
                    }
                }
            }
            for (int bb = 0; bb < 3; ++bb) {
                const int j = (bb + 1) % 3, l = (bb + 2) % 3;
                const double coeff = weight * rho / (2.0 * c_au);
                J[3 * j + bb] += coeff * (pt[l] - gauge[l]);
                J[3 * l + bb] -= coeff * (pt[j] - gauge[j]);
            }
            const double dra[3] = {
                pt[0] - job->calculation_wfn->atom_xyz[3 * a],
                pt[1] - job->calculation_wfn->atom_xyz[3 * a + 1],
                pt[2] - job->calculation_wfn->atom_xyz[3 * a + 2]
            };
            for (int bb = 0; bb < 3; ++bb) {
                F_flux[(size_t)a * 9u + 0u * 3u + (size_t)bb] += J[0 * 3 + bb];
                F_flux[(size_t)a * 9u + 1u * 3u + (size_t)bb] += J[1 * 3 + bb];
                F_flux[(size_t)a * 9u + 2u * 3u + (size_t)bb] += J[2 * 3 + bb];

                chi_loc[(size_t)a * 9u + 0u * 3u + (size_t)bb] += inv_2c * (dra[1] * J[2 * 3 + bb] - dra[2] * J[1 * 3 + bb]);
                chi_loc[(size_t)a * 9u + 1u * 3u + (size_t)bb] += inv_2c * (dra[2] * J[0 * 3 + bb] - dra[0] * J[2 * 3 + bb]);
                chi_loc[(size_t)a * 9u + 2u * 3u + (size_t)bb] += inv_2c * (dra[0] * J[1 * 3 + bb] - dra[1] * J[0 * 3 + bb]);
            }

            /* Biot-Savart NMR isotropic shielding at every target nucleus N from basin A */
            const int32_t generator = (int32_t)(k / grid->n_per_center);
            const aim_int local_point = k % grid->n_per_center;
            const int32_t radial_shell = (int32_t)(local_point / grid->n_angular);
            for (int32_t nuc = 0; nuc < nat; ++nuc) {
                double drn[3] = {
                    pt[0] - job->calculation_wfn->atom_xyz[3 * nuc + 0],
                    pt[1] - job->calculation_wfn->atom_xyz[3 * nuc + 1],
                    pt[2] - job->calculation_wfn->atom_xyz[3 * nuc + 2]
                };
                if (generator == nuc) {
                    memcpy(drn, grid->pts_offset_xyz + 3 * k, 3u * sizeof(double));
                }
                const double r2 = drn[0] * drn[0] + drn[1] * drn[1] + drn[2] * drn[2];
                const double r = sqrt(r2);
                if (r == 0.0) continue;
                const double r3 = r2 * r;
                double trace_bs =
                    (drn[1] * J[2 * 3 + 0] - drn[2] * J[1 * 3 + 0]) +
                    (drn[2] * J[0 * 3 + 1] - drn[0] * J[2 * 3 + 1]) +
                    (drn[0] * J[1 * 3 + 2] - drn[1] * J[0 * 3 + 2]);
                if (a == nuc && generator == nuc && radial_shell < job->target_owned_shells[nuc]) {
                    const double *J0 = job->target_current + 9u * (size_t)nuc;
                    const double constant_trace =
                        (drn[1] * J0[2 * 3 + 0] - drn[2] * J0[1 * 3 + 0]) +
                        (drn[2] * J0[0 * 3 + 1] - drn[0] * J0[2 * 3 + 1]) +
                        (drn[0] * J0[1 * 3 + 2] - drn[1] * J0[0 * 3 + 2]);
                    trace_bs -= grid->pts_raw_w[k] * constant_trace;
                }
                /* Convert induced B_ind(N)/B_0 to ppm shielding tensor trace/3 (sign: opposing B_0 is +) */
                sig_mat[(size_t)nuc * (size_t)nat + (size_t)a] -=
                    (AIM_RSP_PPM / (3.0 * c_au * r3)) * trace_bs;
            }
        }
        job->blk_status[blk] = brc;
    }
    free(ao_j);
}

int32_t aim_eval_magnetic_response(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    aim_magnetic_atom_result *atoms_out,
    double *nmr_basin_matrix_ppm_out,
    aim_magnetic_response_report *rep_out)
{
    if (!wfn || wfn->n_atoms <= 0 || wfn->nao <= 0) return AIM_ERR_ARG;
    const double c_au = aim_wfn_c_au(wfn); /* the c of the state, also for a basis recontracted below */
    aim_wfn *owned_response = NULL;
    const aim_wfn *response_wfn = wfn;
    /* a state that carries an attached magnetic response may be a correlated one, with fractional natural orbitals (mode 2) */
    int32_t rc = aim_rsp_recontract_wfx_basis_ext(wfn, wfn->mag_response ? 2 : 0, &owned_response, &response_wfn);
    if (rc != AIM_OK) return rc;
    aim_rsp_centered_wfn_view centered;
    rc = aim_rsp_center_wfn_view(response_wfn, &centered);
    if (rc != AIM_OK) {
        aim_wfn_destroy(owned_response);
        return rc;
    }
    const aim_wfn *calculation_wfn = &centered.view;
    int32_t nat = calculation_wfn->n_atoms, n = calculation_wfn->nao;
    if (n > (INT32_MAX-1)/4 || (size_t)n > SIZE_MAX/48u/(size_t)n/sizeof(double) ||
        (size_t)nat > SIZE_MAX/(size_t)nat/sizeof(double) ||
        (size_t)nat > SIZE_MAX / (9u * sizeof(double))) {
        aim_rsp_centered_wfn_view_destroy(&centered);
        aim_wfn_destroy(owned_response);
        return AIM_ERR_RANGE;
    }
    aim_wfn ext;
    memset(&ext, 0, sizeof(ext));
    int ext_owned = 0;
    if (!wfn->mag_response || wfn->mag_response->london != 0) {
        rc = aim_rsp_london_basis(calculation_wfn, &ext);
        if (rc != AIM_OK) {
            free(ext.terms); free(ext.ao_term_off);
            aim_rsp_centered_wfn_view_destroy(&centered);
            aim_wfn_destroy(owned_response);
            return rc;
        }
        ext_owned = 1;
    } else {
        ext = *calculation_wfn;
        ext.jet_group_count = 0;
        ext.jet_group_rep = NULL;
        ext.jet_term_group = NULL;
    }
    int32_t m = ext.nao;
    size_t mm = (size_t)m*m;
    double *D1 = calloc(3u*mm, sizeof(double));
    double chi_mol[9] = {0.0}, coc[3], gauge[3], min_curvature = NAN;
    int32_t n_negative = 0;
    /* London (london=1): coc stays R_charge (moment origin and flux lever arm), gauge is O (diamagnetic term only).
     * Common gauge (london=0): both coc and gauge are attached->moment_origin (= O). */
    aim_rsp_center_of_charge(calculation_wfn, coc);
    for (int d = 0; d < 3; ++d) gauge[d] = coc[d];
    if (wfn->mag_multiplet_size > 1) {
        aim_error_detail_set("degenerate_root_individual_response: root belongs to a degenerate multiplet of %d states; "
                             "evaluate the ensemble aggregate instead", (int)wfn->mag_multiplet_size);
        rc = AIM_ERR_UNSUPPORTED;
    } else if (D1 && wfn->mag_response) {
        const aim_mag_response *attached = wfn->mag_response;
        const size_t ma = (size_t)(attached->london ? 4 : 1) * (size_t)attached->nao;
        const size_t nn_attached = (size_t)attached->nao * (size_t)attached->nao;
        double d0_defect = 0.0;
        if (attached->nao == n && attached->D0 && calculation_wfn->dm1_ao)
            for (size_t i = 0; i < nn_attached; ++i) d0_defect = fmax(d0_defect, fabs(attached->D0[i] - calculation_wfn->dm1_ao[i]));
        if (attached->nao != n || !attached->D1 || !attached->D0 || fabs(attached->c_au - c_au) > 1e-12 * c_au) {
            aim_error_detail_set("magnetic_response_basis_mismatch: the attached response belongs to a different basis or c");
            rc = AIM_ERR_UNSUPPORTED;
        } else if (!(d0_defect < 1e-7)) {
            aim_error_detail_set("magnetic_response_state_mismatch: the zero-order density of the attached response differs from the "
                                 "wavefunction's by %.2e", d0_defect);
            rc = AIM_ERR_UNSUPPORTED;
        } else {
            for (int b = 0; b < 3; ++b)
                for (size_t mu = 0; mu < ma; ++mu)
                    memcpy(D1 + (size_t)b * mm + mu * (size_t)m, attached->D1 + ((size_t)b * ma + mu) * ma, ma * sizeof(double));
            memcpy(chi_mol, attached->chi, sizeof(chi_mol));
            min_curvature = attached->min_curvature;
            n_negative = attached->n_negative;
            for (int d = 0; d < 3; ++d) gauge[d] = attached->gauge_origin[d] - response_wfn->atom_xyz[d];
            if (!attached->london)
                for (int d = 0; d < 3; ++d) coc[d] = attached->moment_origin[d] - response_wfn->atom_xyz[d];
            rc = AIM_OK;
        }
    } else rc = D1 ? aim_rsp_london_cphf(ctx, calculation_wfn, &ext, coc, D1, chi_mol,
                                  &min_curvature, &n_negative) : AIM_ERR_NOMEM;
    if (rc != AIM_OK) {
        if (ext_owned) { free(ext.terms); free(ext.ao_term_off); }
        free(D1);
        aim_rsp_centered_wfn_view_destroy(&centered);
        aim_wfn_destroy(owned_response);
        return rc;
    }

    aim_rsp_grid grid;
    rc = aim_rsp_build_grid(ctx, calculation_wfn, calculation_wfn, 1, &grid);
    if (rc != AIM_OK) {
        if (ext_owned) { free(ext.terms); free(ext.ao_term_off); }
        free(D1);
        aim_rsp_centered_wfn_view_destroy(&centered);
        aim_wfn_destroy(owned_response);
        return rc;
    }

    double *ao_j = calloc(4u*(size_t)m, sizeof(double));
    double *chi_loc = (double *)calloc((size_t)nat * 9u, sizeof(double));
    double *F_flux = (double *)calloc((size_t)nat * 9u, sizeof(double));
    double *sig_mat = (double *)calloc((size_t)nat * (size_t)nat, sizeof(double));
    double *target_current = (double *)calloc((size_t)nat * 9u, sizeof(double));
    int32_t *target_owned_shells = (int32_t *)calloc((size_t)nat, sizeof(int32_t));
    if (!ao_j || !chi_loc || !F_flux || !sig_mat || !target_current || !target_owned_shells) {
        free(ao_j); free(chi_loc); free(F_flux); free(sig_mat); free(target_current); free(target_owned_shells);
        aim_rsp_free_grid(&grid);
        if (ext_owned) { free(ext.terms); free(ext.ao_term_off); }
        free(D1);
        aim_rsp_centered_wfn_view_destroy(&centered);
        aim_wfn_destroy(owned_response);
        return AIM_ERR_NOMEM;
    }

    /* The NMR kernel has a removable angular singularity at each target nucleus.
     * Store the constant Taylor coefficient of the induced current there, and
     * identify complete atom-centered shells lying wholly in the target basin.
     * On those shells the unpartitioned constant-current kernel integrates to
     * zero exactly, so subtracting it leaves an O(1/r) integrand before volume
     * weighting instead of a cancellation-sensitive O(1/r^2) angular term. */
    for (int32_t nuc = 0; nuc < nat; ++nuc) {
        const double *center = calculation_wfn->atom_xyz + 3u * (size_t)nuc;
        double *J0 = target_current + 9u * (size_t)nuc;
        rc = aim_eval_ao_jet(&ext, center, 1, ao_j);
        if (rc != AIM_OK) goto finish_response;
        double rho0 = 0.0;
        for (int mu = 0; mu < m; ++mu) {
            if (ao_j[mu] == 0.0) continue;
            const int nket = mu < n ? m : n;
            for (int nu = 0; nu < nket; ++nu) {
                if (mu < n && nu < n)
                    rho0 += ao_j[mu] * ao_j[nu] * calculation_wfn->dm1_ao[(size_t)mu * (size_t)n + (size_t)nu];
                for (int b = 0; b < 3; ++b) {
                    const double v = ao_j[mu] * D1[(size_t)b * mm + (size_t)mu * (size_t)m + (size_t)nu];
                    for (int d = 0; d < 3; ++d)
                        J0[3 * d + b] += v * ao_j[(size_t)(d + 1) * (size_t)m + (size_t)nu];
                }
            }
        }
        for (int b = 0; b < 3; ++b) {
            const int j = (b + 1) % 3, l = (b + 2) % 3;
            const double coeff = rho0 / (2.0 * c_au);
            J0[3 * j + b] += coeff * (center[l] - gauge[l]);
            J0[3 * l + b] -= coeff * (center[j] - gauge[j]);
        }
        if (!isfinite(rho0) || !aim_all_finite(J0, 9)) {
            rc = AIM_ERR_RANGE;
            goto finish_response;
        }
        double nearest2 = INFINITY;
        for (int32_t other = 0; other < nat; ++other) {
            if (other == nuc) continue;
            double d2 = 0.0;
            for (int d = 0; d < 3; ++d) {
                const double delta = center[d] - calculation_wfn->atom_xyz[3 * other + d];
                d2 += delta * delta;
            }
            nearest2 = fmin(nearest2, d2);
        }
        const double local_radius = isfinite(nearest2) ? 0.25 * sqrt(nearest2) : 1.0;
        const double local_radius2 = local_radius * local_radius;
        for (int32_t ir = 0; ir < grid.n_radial; ++ir) {
            const aim_int first = (aim_int)nuc * grid.n_per_center +
                                  (aim_int)ir * (aim_int)grid.n_angular;
            const double *offset = grid.pts_offset_xyz + 3 * first;
            const double radial2 = offset[0] * offset[0] + offset[1] * offset[1] + offset[2] * offset[2];
            if (!(radial2 <= local_radius2)) break;
            int all_owned = 1;
            for (int32_t ia = 0; ia < grid.n_angular; ++ia) {
                const aim_int k = (aim_int)nuc * grid.n_per_center +
                                  (aim_int)ir * (aim_int)grid.n_angular + (aim_int)ia;
                if (grid.pts_owner[k] != nuc) {
                    all_owned = 0;
                    break;
                }
            }
            if (!all_owned) break;
            ++target_owned_shells[nuc];
        }
    }

    /* Partition [0, grid.n_pts) into fixed-size blocks independent of thread count and reduce in block order
     * so 1-thread and N-thread evaluations produce identical IEEE-754 sums. */
    if (grid.n_pts > 0) {
        const size_t nat9 = (size_t)nat * 9u, nat2 = (size_t)nat * (size_t)nat;
        const aim_int n_blocks = (grid.n_pts + (aim_int)AIM_MAG_GRID_BLOCK - 1) / (aim_int)AIM_MAG_GRID_BLOCK;
        const size_t nb = (size_t)n_blocks;
        if (nb > SIZE_MAX / nat9 / sizeof(double) || nb > SIZE_MAX / nat2 / sizeof(double) ||
            nb > SIZE_MAX / sizeof(int32_t)) {
            rc = AIM_ERR_RANGE;
            goto finish_response;
        }
        double *blk_chi_loc = calloc(nb * nat9, sizeof(double));
        double *blk_F_flux = calloc(nb * nat9, sizeof(double));
        double *blk_sig_mat = calloc(nb * nat2, sizeof(double));
        int32_t *blk_status = calloc(nb, sizeof(int32_t));
        if (!blk_chi_loc || !blk_F_flux || !blk_sig_mat || !blk_status) {
            free(blk_chi_loc); free(blk_F_flux); free(blk_sig_mat); free(blk_status);
            rc = AIM_ERR_NOMEM;
            goto finish_response;
        }
        aim_mag_grid_block_job mjob = {
            &ext, calculation_wfn, &grid, D1, gauge, target_current, target_owned_shells,
            c_au, nat, n, m, blk_chi_loc, blk_F_flux, blk_sig_mat, blk_status
        };
        aim_parallel_for(ctx, n_blocks, aim_mag_grid_block_worker, &mjob);
        for (size_t blk = 0; blk < nb; ++blk) {
            if (blk_status[blk] != AIM_OK) { rc = blk_status[blk]; break; }
            for (size_t i = 0; i < nat9; ++i) {
                chi_loc[i] += blk_chi_loc[blk * nat9 + i];
                F_flux[i] += blk_F_flux[blk * nat9 + i];
            }
            for (size_t i = 0; i < nat2; ++i) {
                sig_mat[i] += blk_sig_mat[blk * nat2 + i];
            }
        }
        free(blk_chi_loc); free(blk_F_flux); free(blk_sig_mat); free(blk_status);
        if (rc != AIM_OK) goto finish_response;
    }

    double sum_chi_loc[9] = {0.0};
    double sum_chi_flx[9] = {0.0};
    double inv_2c = 1.0 / (2.0 * c_au);
    for (int32_t a = 0; a < nat; ++a) {
        double ra[3] = {
            calculation_wfn->atom_xyz[3 * a + 0] - coc[0],
            calculation_wfn->atom_xyz[3 * a + 1] - coc[1],
            calculation_wfn->atom_xyz[3 * a + 2] - coc[2]
        };
        const double *Fa = F_flux + (size_t)a * 9u;
        const double *La = chi_loc + (size_t)a * 9u;
        double flx[9] = {0.0};
        for (int b = 0; b < 3; ++b) {
            flx[0 * 3 + b] = inv_2c * (ra[1] * Fa[2 * 3 + b] - ra[2] * Fa[1 * 3 + b]);
            flx[1 * 3 + b] = inv_2c * (ra[2] * Fa[0 * 3 + b] - ra[0] * Fa[2 * 3 + b]);
            flx[2 * 3 + b] = inv_2c * (ra[0] * Fa[1 * 3 + b] - ra[1] * Fa[0 * 3 + b]);
        }
        for (int k = 0; k < 9; ++k) {
            sum_chi_loc[k] += La[k];
            sum_chi_flx[k] += flx[k];
        }
        if (atoms_out) {
            atoms_out[a].atom_index = a;
            atoms_out[a].chi_iso_local_au = (La[0] + La[4] + La[8]) / 3.0;
            atoms_out[a].chi_iso_flux_au  = (flx[0] + flx[4] + flx[8]) / 3.0;
            atoms_out[a].chi_iso_total_au = atoms_out[a].chi_iso_local_au + atoms_out[a].chi_iso_flux_au;
            atoms_out[a].chi_zz_local_au  = La[8];
            atoms_out[a].chi_zz_flux_au   = flx[8];
            atoms_out[a].chi_zz_total_au  = La[8] + flx[8];

            double intra = sig_mat[(size_t)a * (size_t)nat + (size_t)a];
            double neigh = 0.0;
            for (int32_t src = 0; src < nat; ++src) {
                if (src != a) neigh += sig_mat[(size_t)a * (size_t)nat + (size_t)src];
            }
            atoms_out[a].nmr_sigma_intra_basin_ppm = intra;
            atoms_out[a].nmr_sigma_neighbor_flux_ppm = neigh;
            atoms_out[a].nmr_sigma_iso_ppm = intra + neigh;
        }
    }

    if (nmr_basin_matrix_ppm_out) {
        memcpy(nmr_basin_matrix_ppm_out, sig_mat, (size_t)nat * (size_t)nat * sizeof(double));
    }

    if (rep_out) {
        memset(rep_out, 0, sizeof(*rep_out));
        rep_out->n_atoms = nat;
        rep_out->chi_iso_mol_au = (chi_mol[0] + chi_mol[4] + chi_mol[8]) / 3.0;
        rep_out->chi_iso_keith_local_sum_au = (sum_chi_loc[0] + sum_chi_loc[4] + sum_chi_loc[8]) / 3.0;
        rep_out->chi_iso_flux_corr_sum_au = (sum_chi_flx[0] + sum_chi_flx[4] + sum_chi_flx[8]) / 3.0;
        rep_out->chi_zz_mol_au = chi_mol[8];
        rep_out->chi_zz_keith_local_sum_au = sum_chi_loc[8];
        rep_out->chi_zz_flux_corr_sum_au = sum_chi_flx[8];
        rep_out->keith_local_fraction = (fabs(chi_mol[8]) > 1e-15)
                                          ? (sum_chi_loc[8] / chi_mol[8]) : 1.0;
        double err = 0.0;
        for (int k = 0; k < 9; ++k) {
            err += fabs((sum_chi_loc[k] + sum_chi_flx[k]) - chi_mol[k]);
        }
        rep_out->closure_error_chi = err;
        rep_out->smallest_rotation_curvature_ha = min_curvature;
        rep_out->n_negative_rotation_curvatures = n_negative;
    }

finish_response:
    free(ao_j); free(chi_loc); free(F_flux); free(sig_mat);
    free(target_current); free(target_owned_shells);
    aim_rsp_free_grid(&grid);
    if (ext_owned) { free(ext.terms); free(ext.ao_term_off); }
    free(D1);
    aim_rsp_centered_wfn_view_destroy(&centered);
    aim_wfn_destroy(owned_response);
    return rc;
}

/* -------------------------------------------------------------------------
 * Origin-Invariant Electric CPHF & Leibniz-Reynolds Moving-IAS Polarizability
 * ------------------------------------------------------------------------- */

static int32_t aim_rsp_real_rotation_density(
    int n, const double *C, int p, int i, double coeff, double *D)
{
    const double *cp = C + (size_t)p * (size_t)n;
    const double *ci = C + (size_t)i * (size_t)n;
    int32_t rc = aim_dger(n, n, coeff, cp, ci, D, n);
    if (rc == AIM_OK) rc = aim_dger(n, n, coeff, ci, cp, D, n);
    return rc;
}

static int32_t aim_rsp_electric_cphf(
    aim_ctx *ctx,
    const aim_wfn *w,
    const double origin[3],
    double *C_mo_out,
    double *C1_occ_out,
    double *D1_out,
    double mu_mol_out[3],
    double alpha_mol_out[9],
    double *min_curvature_out,
    int32_t *n_negative_out,
    int32_t *n_occ_out,
    double *occ_val_out,
    aim_rsp_null_mode *null_mode_out)
{
    int32_t n = w->nao;
    int single = fabs(w->nelec - 1.0) < 1e-6;
    if (null_mode_out) {
        null_mode_out->occupied = -1;
        null_mode_out->virt = -1;
        null_mode_out->eigenvalue = 0.0;
        null_mode_out->ratio = 0.0;
    }
    if (!w->dm1_ao || !w->no_occ || w->wfx_is_spinor || w->mo_C_im || w->n_edf ||
        w->no_exchange || (w->n_xc_modes &&
                           !((single && aim_rsp_exact_one_electron_cumulant(w)) ||
                             (!single && aim_rsp_exact_rhf_determinant_exchange(w)))) ||
        w->n_freq1 || w->n_freq2 || w->nuclear_vel ||
        w->em_n_pulse_modes || w->em_has_vec_potential || w->em_london_giao ||
        w->em_has_gauge_origin || w->has_ext_field_frame)
        return AIM_ERR_UNSUPPORTED;
    if (!aim_rsp_spin_labels_supported(w, single)) return AIM_ERR_UNSUPPORTED;
    for (int d = 0; d < 3; ++d)
        if (w->ext_efield[d] != 0.0 || w->ext_bfield[d] != 0.0)
            return AIM_ERR_UNSUPPORTED;
    if (n <= 0 || (size_t)n > SIZE_MAX / (size_t)n / 16u) return AIM_ERR_ARG;

    double occ = single ? 1.0 : 2.0;
    int32_t no = 0;
    for (int32_t i = 0; i < w->n_no; ++i) {
        if (fabs(w->no_occ[i] - occ) < 1e-6) ++no;
        else if (fabs(w->no_occ[i]) > 1e-6) return AIM_ERR_UNSUPPORTED;
    }
    if (no < 1 || no > n || fabs((double)no * occ - w->nelec) > 1e-6) return AIM_ERR_UNSUPPORTED;
    int32_t nv = n - no;
    int32_t nrot = no * nv;
    size_t nn = (size_t)n * (size_t)n;
    if (nn > (size_t)INT32_MAX) return AIM_ERR_RANGE;

    double *S = calloc(nn, sizeof(double));
    double *F = calloc(nn, sizeof(double));
    double *V = calloc(nn, sizeof(double));
    double *J = calloc(nn, sizeof(double));
    double *K = calloc(nn, sizeof(double));
    double *dip = calloc(3u * nn, sizeof(double));
    double *eps = calloc((size_t)n, sizeof(double));
    double *trial = calloc(nn, sizeof(double));
    double *resp = calloc(nn, sizeof(double));
    double *S_chk = calloc(nn, sizeof(double));
    aim_ints *ints = NULL;
    if (!S || !F || !V || !J || !K || !dip || !eps || !trial || !resp || !S_chk) {
        free(S); free(F); free(V); free(J); free(K); free(dip); free(eps); free(trial); free(resp); free(S_chk);
        return AIM_ERR_NOMEM;
    }

    int32_t rc = aim_md_int1e(w, S, F, V);
    if (rc == AIM_OK) rc = aim_md_int1e_multipole(w, origin, 1, dip, NULL);
    if (rc == AIM_OK && !single) {
        ints = aim_ints_create(w);
        if (!ints) rc = AIM_ERR_NOMEM;
        if (rc == AIM_OK) rc = aim_ints_jk(ctx, ints, 1, w->dm1_ao, 0.0, J, K, NULL);
    }
    if (rc == AIM_OK) rc = aim_daxpy((int32_t)nn, 1.0, V, F);
    if (rc == AIM_OK && !single) {
        rc = aim_daxpy((int32_t)nn, 1.0, J, F);
        if (rc == AIM_OK) rc = aim_daxpy((int32_t)nn, -0.5, K, F);
    }
    if (rc == AIM_OK) rc = aim_rsp_solve_mo_spectrum(w, F, C_mo_out, eps, S_chk);
    /* Verify w->dm1_ao is a stationary RHF/1e eigen-projector in S_chk */
    if (rc == AIM_OK) rc = aim_dgemm(1, 0, n, n, no, occ, C_mo_out, C_mo_out, 0.0, trial);
    if (rc == AIM_OK) rc = aim_daxpy((int32_t)nn, -1.0, w->dm1_ao, trial);
    if (rc == AIM_OK) rc = aim_dgemm(0, 0, n, n, n, 1.0, trial, S_chk, 0.0, resp);
    if (rc == AIM_OK) rc = aim_dgemm(0, 0, n, n, n, 1.0, resp, resp, 0.0, trial);
    if (rc == AIM_OK) {
        double tr = 0.0;
        for (int32_t mu = 0; mu < n; ++mu) tr += trial[(size_t)mu * (size_t)n + (size_t)mu];
        if (!(tr <= 1e-10 * fmax(1.0, w->nelec)) || !isfinite(tr)) rc = AIM_ERR_UNSUPPORTED;
    }

    if (rc == AIM_OK) {
        for (int a = 0; a < 3; ++a) {
            double el_dip = 0.0;
            aim_ddot((int32_t)nn, w->dm1_ao, dip + (size_t)a * nn, &el_dip);
            double nuc_dip = 0.0;
            for (int32_t c = 0; c < w->n_atoms; ++c) {
                nuc_dip += w->atomic_Z[c] * (w->atom_xyz[3 * c + a] - origin[a]);
            }
            mu_mol_out[a] = nuc_dip - el_dip;
        }
    }

    *min_curvature_out = NAN;
    *n_negative_out = 0;
    size_t nr = nrot > 0 ? (size_t)nrot : 1u;
    double *rhs = calloc(3u * nr, sizeof(double));
    double *U = calloc(3u * nr, sizeof(double));
    if (!rhs || !U) {
        rc = AIM_ERR_NOMEM;
    }
    if (rc == AIM_OK && nrot > 0) {
        for (int b = 0; b < 3 && rc == AIM_OK; ++b) {
            rc = aim_rsp_transform_mo(n, C_mo_out, dip + (size_t)b * nn, resp, trial);
            if (rc != AIM_OK) break;
            for (int32_t i = 0; i < no; ++i) {
                for (int32_t a = no; a < n; ++a) {
                    size_t row = (size_t)i * (size_t)nv + (size_t)(a - no);
                    rhs[3u * row + (size_t)b] = -trial[(size_t)a * (size_t)n + (size_t)i];
                }
            }
        }
        if (rc == AIM_OK && single) {
            double mcurv = DBL_MAX;
            double response_scale = 0.0;
            for (int32_t i = 0; i < no; ++i) {
                for (int32_t a = no; a < n; ++a) {
                    response_scale = fmax(response_scale, fabs(eps[a] - eps[i]));
                }
            }
            for (int32_t i = 0; i < no; ++i) {
                for (int32_t a = no; a < n; ++a) {
                    double de = eps[a] - eps[i];
                    if (de < mcurv) mcurv = de;
                    if (de < 0.0) ++(*n_negative_out);
                    if (!(fabs(de) > 1e-12)) {
                        rc = AIM_ERR_PRECISION;
                        if (null_mode_out) {
                            null_mode_out->occupied = i;
                            null_mode_out->virt = a - no;
                            null_mode_out->eigenvalue = de;
                            null_mode_out->ratio = response_scale > 0.0 ? fabs(de) / response_scale : 0.0;
                        }
                        break;
                    }
                    size_t row = (size_t)i * (size_t)nv + (size_t)(a - no);
                    for (int b = 0; b < 3; ++b) U[3u * row + (size_t)b] = rhs[3u * row + (size_t)b] / de;
                }
            }
            *min_curvature_out = mcurv;
        } else if (rc == AIM_OK && nrot <= 384) {
            if (nr > SIZE_MAX / nr / sizeof(double)) rc = AIM_ERR_RANGE;
            double *A = rc == AIM_OK ? calloc(nr * nr, sizeof(double)) : NULL;
            double *eval = rc == AIM_OK ? malloc(nr * sizeof(double)) : NULL;
            double *modes = rc == AIM_OK ? malloc(nr * nr * sizeof(double)) : NULL;
            double *Xrot = rc == AIM_OK ? malloc(3u * nr * sizeof(double)) : NULL;
            int32_t batch_cap = nrot < 32 ? nrot : 32;
            double *D_bat = rc == AIM_OK ? calloc((size_t)batch_cap * nn, sizeof(double)) : NULL;
            double *J_bat = rc == AIM_OK ? calloc((size_t)batch_cap * nn, sizeof(double)) : NULL;
            double *K_bat = rc == AIM_OK ? calloc((size_t)batch_cap * nn, sizeof(double)) : NULL;
            if (!A || !eval || !modes || !Xrot || !D_bat || !J_bat || !K_bat) {
                rc = AIM_ERR_NOMEM;
            } else {
                for (int32_t c0 = 0; c0 < nrot && rc == AIM_OK; c0 += batch_cap) {
                    int32_t nb = (c0 + batch_cap <= nrot) ? batch_cap : (nrot - c0);
                    memset(D_bat, 0, (size_t)nb * nn * sizeof(double));
                    for (int32_t q = 0; q < nb && rc == AIM_OK; ++q) {
                        int32_t col = c0 + q;
                        int32_t j = col / nv;
                        int32_t p = no + (col % nv);
                        A[(size_t)col * nr + (size_t)col] = eps[p] - eps[j];
                        rc = aim_rsp_real_rotation_density(n, C_mo_out, p, j, occ, D_bat + (size_t)q * nn);
                    }
                    if (rc == AIM_OK) rc = aim_ints_jk(ctx, ints, nb, D_bat, 0.0, J_bat, K_bat, NULL);
                    for (int32_t q = 0; q < nb && rc == AIM_OK; ++q) {
                        int32_t col = c0 + q;
                        for (size_t u = 0; u < nn; ++u) {
                            trial[u] = J_bat[(size_t)q * nn + u] - 0.5 * K_bat[(size_t)q * nn + u];
                        }
                        rc = aim_rsp_transform_mo(n, C_mo_out, trial, resp, trial);
                        if (rc != AIM_OK) break;
                        for (int32_t i = 0; i < no; ++i) {
                            for (int32_t a = no; a < n; ++a) {
                                size_t row = (size_t)i * (size_t)nv + (size_t)(a - no);
                                A[row * nr + (size_t)col] += trial[(size_t)a * (size_t)n + (size_t)i];
                            }
                        }
                    }
                }
                /* Enforce exact floating symmetry before symmetric eigensolver */
                for (size_t r = 0; r < nr && rc == AIM_OK; ++r) {
                    for (size_t c = r + 1; c < nr; ++c) {
                        double sym = 0.5 * (A[r * nr + c] + A[c * nr + r]);
                        A[r * nr + c] = sym;
                        A[c * nr + r] = sym;
                    }
                }
                if (rc == AIM_OK) rc = aim_dsyev(nrot, A, eval, modes);
                if (rc == AIM_OK) {
                    double scale = fmax(fabs(eval[0]), fabs(eval[nrot - 1]));
                    *min_curvature_out = eval[0];
                    for (int32_t k = 0; k < nrot; ++k) {
                        if (!(fabs(eval[k]) > AIM_RSP_NULL_MODE_RATIO * scale)) {
                            rc = AIM_ERR_PRECISION;
                            if (null_mode_out) {
                                /* the mode is the column k of modes, its rows are the pairs (occupied i, virtual a) in the
                                 * order of the Hessian: row = i * nv + (a - no) */
                                size_t best = 0;
                                double weight = 0.0;
                                for (size_t row = 0; row < nr; ++row) {
                                    const double c = fabs(modes[row * nr + (size_t)k]);
                                    if (c > weight) { weight = c; best = row; }
                                }
                                null_mode_out->occupied = (int32_t)(best / (size_t)nv);
                                null_mode_out->virt = (int32_t)(best % (size_t)nv);
                                null_mode_out->eigenvalue = eval[k];
                                null_mode_out->ratio = fabs(eval[k]) / scale;
                            }
                            break;
                        }
                        if (eval[k] < 0.0) ++(*n_negative_out);
                    }
                    if (rc == AIM_OK) rc = aim_dgemm(1, 0, nrot, 3, nrot, 1.0, modes, rhs, 0.0, Xrot);
                    for (int32_t k = 0; k < nrot && rc == AIM_OK; ++k) {
                        rc = aim_dscal(3, 1.0 / eval[k], Xrot + 3u * (size_t)k);
                    }
                    if (rc == AIM_OK) rc = aim_dgemm(0, 0, nrot, 3, nrot, 1.0, modes, Xrot, 0.0, U);
                }
            }
            free(A); free(eval); free(modes); free(Xrot); free(D_bat); free(J_bat); free(K_bat);
        } else if (rc == AIM_OK) {
            /* Preconditioned Conjugate Gradient for larger bases (C3H8, n-C4H10, C6H6) */
            double *diag = calloc(nr, sizeof(double));
            double *rvec = calloc(3u * nr, sizeof(double));
            double *zvec = calloc(3u * nr, sizeof(double));
            double *pvec = calloc(3u * nr, sizeof(double));
            double *Ap = calloc(3u * nr, sizeof(double));
            double *D3 = calloc(3u * nn, sizeof(double));
            double *J3 = calloc(3u * nn, sizeof(double));
            double *K3 = calloc(3u * nn, sizeof(double));
            if (!diag || !rvec || !zvec || !pvec || !Ap || !D3 || !J3 || !K3) {
                rc = AIM_ERR_NOMEM;
            } else {
                double mcurv = DBL_MAX;
                for (int32_t i = 0; i < no; ++i) {
                    for (int32_t a = no; a < n; ++a) {
                        size_t row = (size_t)i * (size_t)nv + (size_t)(a - no);
                        double de = eps[a] - eps[i];
                        diag[row] = (fabs(de) > 1e-8) ? de : 1.0;
                        if (de < mcurv) mcurv = de;
                    }
                }
                double rz_old[3] = {0.0, 0.0, 0.0};
                double rhs_nrm2 = 0.0;
                for (size_t row = 0; row < nr; ++row) {
                    for (int b = 0; b < 3; ++b) {
                        double rv = rhs[3u * row + (size_t)b];
                        rhs_nrm2 += rv * rv;
                        rvec[3u * row + (size_t)b] = rv;
                        zvec[3u * row + (size_t)b] = rv / diag[row];
                        pvec[3u * row + (size_t)b] = zvec[3u * row + (size_t)b];
                        rz_old[b] += rv * zvec[3u * row + (size_t)b];
                    }
                }
                double tol_cg = 1e-11 * sqrt(fmax(rhs_nrm2, 1e-20));
                int active[3] = {rz_old[0] > 0.0, rz_old[1] > 0.0, rz_old[2] > 0.0};
                for (int it = 0; it < 64 && rc == AIM_OK && (active[0] || active[1] || active[2]); ++it) {
                    memset(D3, 0, 3u * nn * sizeof(double));
                    for (int b = 0; b < 3 && rc == AIM_OK; ++b) {
                        if (!active[b]) continue;
                        for (int32_t i = 0; i < no && rc == AIM_OK; ++i) {
                            for (int32_t a = no; a < n && rc == AIM_OK; ++a) {
                                double pv = pvec[3u * ((size_t)i * (size_t)nv + (size_t)(a - no)) + (size_t)b];
                                if (fabs(pv) > 1e-18) {
                                    rc = aim_rsp_real_rotation_density(n, C_mo_out, a, i, occ * pv, D3 + (size_t)b * nn);
                                }
                            }
                        }
                    }
                    if (rc == AIM_OK) rc = aim_ints_jk(ctx, ints, 3, D3, 0.0, J3, K3, NULL);
                    for (int b = 0; b < 3 && rc == AIM_OK; ++b) {
                        if (!active[b]) continue;
                        for (size_t u = 0; u < nn; ++u) {
                            trial[u] = J3[(size_t)b * nn + u] - 0.5 * K3[(size_t)b * nn + u];
                        }
                        rc = aim_rsp_transform_mo(n, C_mo_out, trial, resp, trial);
                        if (rc != AIM_OK) break;
                        double pAp = 0.0, p2 = 0.0;
                        for (int32_t i = 0; i < no; ++i) {
                            for (int32_t a = no; a < n; ++a) {
                                size_t row = (size_t)i * (size_t)nv + (size_t)(a - no);
                                double pv = pvec[3u * row + (size_t)b];
                                double av = (eps[a] - eps[i]) * pv + trial[(size_t)a * (size_t)n + (size_t)i];
                                Ap[3u * row + (size_t)b] = av;
                                pAp += pv * av;
                                p2 += pv * pv;
                            }
                        }
                        if (p2 > 0.0) {
                            double rq = pAp / p2;
                            if (rq < mcurv) mcurv = rq;
                            if (rq <= 0.0) ++(*n_negative_out);
                        }
                        if (!(pAp > 1e-24)) { active[b] = 0; continue; }
                        double alpha = rz_old[b] / pAp;
                        double rz_new = 0.0, res2 = 0.0;
                        for (size_t row = 0; row < nr; ++row) {
                            size_t idx = 3u * row + (size_t)b;
                            U[idx] += alpha * pvec[idx];
                            rvec[idx] -= alpha * Ap[idx];
                            zvec[idx] = rvec[idx] / diag[row];
                            rz_new += rvec[idx] * zvec[idx];
                            res2 += rvec[idx] * rvec[idx];
                        }
                        if (sqrt(res2) <= tol_cg || !(rz_new > 1e-32)) {
                            active[b] = 0;
                        } else {
                            double beta = rz_new / rz_old[b];
                            for (size_t row = 0; row < nr; ++row) {
                                size_t idx = 3u * row + (size_t)b;
                                pvec[idx] = zvec[idx] + beta * pvec[idx];
                            }
                            rz_old[b] = rz_new;
                        }
                    }
                }
                *min_curvature_out = mcurv;
            }
            free(diag); free(rvec); free(zvec); free(pvec); free(Ap); free(D3); free(J3); free(K3);
        }
    }

    if (rc == AIM_OK) {
        memset(C1_occ_out, 0, 3u * (size_t)no * (size_t)n * sizeof(double));
        memset(D1_out, 0, 3u * nn * sizeof(double));
        for (int b = 0; b < 3 && rc == AIM_OK; ++b) {
            double *c1b = C1_occ_out + (size_t)b * (size_t)no * (size_t)n;
            double *d1b = D1_out + (size_t)b * nn;
            for (int32_t i = 0; i < no; ++i) {
                for (int32_t a = no; a < n; ++a) {
                    size_t row = (size_t)i * (size_t)nv + (size_t)(a - no);
                    double uai = U[3u * row + (size_t)b];
                    if (uai == 0.0) continue;
                    const double *ca = C_mo_out + (size_t)a * (size_t)n;
                    double *c1i = c1b + (size_t)i * (size_t)n;
                    for (int32_t mu = 0; mu < n; ++mu) c1i[mu] += uai * ca[mu];
                    rc = aim_rsp_real_rotation_density(n, C_mo_out, a, i, occ * uai, d1b);
                    if (rc != AIM_OK) break;
                }
                if (rc != AIM_OK) break;
            }
            if (rc != AIM_OK) break;
            for (int a = 0; a < 3; ++a) {
                double dot = 0.0;
                aim_ddot((int32_t)nn, dip + (size_t)a * nn, d1b, &dot);
                alpha_mol_out[3 * a + b] = -dot;
            }
        }
        *n_occ_out = no;
        *occ_val_out = occ;
    }

    free(rhs); free(U);
    aim_ints_destroy(ints);
    free(S); free(F); free(V); free(J); free(K); free(dip); free(eps); free(trial); free(resp); free(S_chk);
    return rc;
}

typedef struct aim_rsp_log_ctx {
    const aim_wfn *wfn;
    const int32_t *group;
    const int32_t *lead;
    int32_t        n_group;
} aim_rsp_log_ctx;

static void aim_rsp_log_density_cb(const void *user, const double x[3], double *scr, double *ln_rho, double g[3])
{
    const aim_rsp_log_ctx *lc = (const aim_rsp_log_ctx *)user;
    (void)aim_eval_logdensity(lc->wfn, lc->group, lc->lead, lc->n_group, NULL, NULL, x, scr, ln_rho, g);
}

static int32_t aim_rsp_log_hessian_cb(const void *user, const double x[3], double *scr, double H[9])
{
    const aim_rsp_log_ctx *lc = (const aim_rsp_log_ctx *)user;
    double rho = 0.0, g[3], hess[9];
    aim_eval_density_point_buf(lc->wfn, x, 2, scr, &rho, g, hess, NULL, NULL, NULL);
    if (!(rho > 1e-300) || !isfinite(rho)) return AIM_ERR_RANGE;
    for (int i = 0; i < 3; ++i) {
        double gi = g[i] / rho;
        for (int j = 0; j < 3; ++j) H[3 * i + j] = hess[3 * i + j] / rho - gi * (g[j] / rho);
    }
    return aim_all_finite(H, 9) ? AIM_OK : AIM_ERR_RANGE;
}

static double aim_rsp_density_cb(const void *user, const double x[3], double *scr)
{
    const aim_rsp_log_ctx *lc = (const aim_rsp_log_ctx *)user;
    double rho = 0.0;
    aim_eval_density_point_buf(lc->wfn, x, 0, scr, &rho, NULL, NULL, NULL, NULL, NULL);
    return rho;
}

typedef struct aim_rsp_elec_grid_job {
    int32_t          nb;
    const double    *centers;
    int32_t          n_r;
    int32_t          n_ang;
    const double    *rad_r;
    const double    *rad_w;
    const double    *ang_dir3;
    const double    *ang_w;
    const aim_basin_field *bf;
    const aim_wfn   *wfn;
    int32_t          nao;
    int32_t          no;
    double           occ;
    const double    *C_mo;
    const double    *C1_occ;
    double          *pts_xyz;
    double          *pts_w;
    double          *pts_rho0;
    double          *pts_rho1;
    int32_t         *pts_owner;
    const aim_sym_group  *sym_grp;
    const aim_sym_orbits *sym_orb;
    const int32_t        *basin_perm;
    int32_t               rotate;   /* the grid of an atom that is the image of another takes rho0 and rotates the vector rho1
                                     * of the representative's point: obs.partner_rotation, verified by the caller */
} aim_rsp_elec_grid_job;

static void aim_rsp_elec_grid_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    aim_rsp_elec_grid_job *jb = (aim_rsp_elec_grid_job *)arg;
    double *scr = malloc((size_t)jb->bf->n_scratch * sizeof(double));
    double *ao = calloc((size_t)jb->nao, sizeof(double));
    double *psi0 = calloc((size_t)jb->no, sizeof(double));
    const int32_t n_per_center = jb->n_r * jb->n_ang;
    for (aim_int k = begin; k < end; ++k) {
        int32_t b = (int32_t)(k / n_per_center);
        if (jb->sym_orb && jb->sym_orb->site_rep[b] != b) continue;
        int32_t rem = (int32_t)(k % n_per_center);
        int32_t ir = rem / jb->n_ang;
        int32_t ia = rem % jb->n_ang;
        double r_val = jb->rad_r[ir];
        double w_r = jb->rad_w[ir];
        const double *d3 = jb->ang_dir3 + 3u * (size_t)ia;
        double pt[3] = {
            jb->centers[3 * b + 0] + r_val * d3[0],
            jb->centers[3 * b + 1] + r_val * d3[1],
            jb->centers[3 * b + 2] + r_val * d3[2]
        };
        double w_bk = aim_rsp_becke_weight(jb->nb, jb->centers, b, pt);
        double w_tot = w_r * jb->ang_w[ia] * w_bk;
        jb->pts_xyz[3 * k + 0] = pt[0];
        jb->pts_xyz[3 * k + 1] = pt[1];
        jb->pts_xyz[3 * k + 2] = pt[2];
        jb->pts_w[k] = w_tot;

        if (!scr || !ao || !psi0) {
            jb->pts_owner[k] = AIM_ERR_NOMEM;
            continue;
        }
        int32_t own = 0;
        if (jb->nb > 1) {
            int unresolved = 0;
            own = aim_basin_owner(jb->bf, pt, 1e-6, scr, NULL, &unresolved, NULL);
            if (own < 0 || own >= jb->nb) own = AIM_ERR_CONVERGE;
            if (unresolved) {
                double rho_chk = jb->bf->density(jb->bf->user, pt, scr);
                if (rho_chk == 0.0 || w_tot == 0.0) {
                    jb->pts_w[k] = 0.0;
                    own = 0;
                } else {
                    own = AIM_ERR_CONVERGE;
                }
            }
        }
        jb->pts_owner[k] = own;
        if (own < 0 || jb->pts_w[k] == 0.0) continue;

        if (aim_eval_ao_jet(jb->wfn, pt, 0, ao) != AIM_OK) {
            jb->pts_owner[k] = AIM_ERR_RANGE;
            continue;
        }
        double rho0 = 0.0;
        for (int32_t i = 0; i < jb->no; ++i) {
            const double *ci = jb->C_mo + (size_t)i * (size_t)jb->nao;
            double v = 0.0;
            for (int32_t mu = 0; mu < jb->nao; ++mu) v += ci[mu] * ao[mu];
            psi0[i] = v;
            rho0 += jb->occ * v * v;
        }
        jb->pts_rho0[k] = rho0;
        for (int dir = 0; dir < 3; ++dir) {
            const double *c1d = jb->C1_occ + (size_t)dir * (size_t)jb->no * (size_t)jb->nao;
            double rho1 = 0.0;
            for (int32_t i = 0; i < jb->no; ++i) {
                const double *c1i = c1d + (size_t)i * (size_t)jb->nao;
                double v1 = 0.0;
                for (int32_t mu = 0; mu < jb->nao; ++mu) v1 += c1i[mu] * ao[mu];
                rho1 += (2.0 * jb->occ) * psi0[i] * v1;
            }
            jb->pts_rho1[3 * k + dir] = rho1;
        }
    }
    free(psi0);
    free(ao);
    free(scr);
}

static void aim_rsp_elec_partner_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    aim_rsp_elec_grid_job *jb = (aim_rsp_elec_grid_job *)arg;
    if (!jb->sym_grp || !jb->sym_orb || !jb->basin_perm) return;
    double *ao = calloc((size_t)jb->nao, sizeof(double));
    double *psi0 = calloc((size_t)jb->no, sizeof(double));
    const int32_t n_per_center = jb->n_r * jb->n_ang;
    for (aim_int k = begin; k < end; ++k) {
        int32_t b = (int32_t)(k / n_per_center);
        int32_t rep = jb->sym_orb->site_rep[b];
        if (rep == b) continue;
        int32_t rem = (int32_t)(k % n_per_center);
        aim_int k_rep = (aim_int)rep * (aim_int)n_per_center + (aim_int)rem;
        int32_t g_idx = jb->sym_orb->site_rep_op[b];
        const aim_sym_op *op = &jb->sym_grp->ops[g_idx];
        double pt[3];
        aim_sym_apply_point(op, jb->sym_grp->com, jb->pts_xyz + 3 * k_rep, pt);
        jb->pts_xyz[3 * k + 0] = pt[0];
        jb->pts_xyz[3 * k + 1] = pt[1];
        jb->pts_xyz[3 * k + 2] = pt[2];
        jb->pts_w[k] = jb->pts_w[k_rep];

        int32_t own_rep = jb->pts_owner[k_rep];
        if (own_rep < 0 || own_rep >= jb->nb) {
            jb->pts_owner[k] = own_rep;
            continue;
        }
        int32_t own = jb->basin_perm[(size_t)g_idx * (size_t)jb->nb + (size_t)own_rep];
        jb->pts_owner[k] = own;
        if (own < 0 || jb->pts_w[k] == 0.0) continue;
        if (jb->rotate) {
            /* rho0(g p) = rho0(p); rho(r; F) is invariant under (g r, R F), so rho1_i(g p) = sum_j R_ij rho1_j(p) */
            const double *r1 = jb->pts_rho1 + 3u * (size_t)k_rep;
            jb->pts_rho0[k] = jb->pts_rho0[k_rep];
            for (int dir = 0; dir < 3; ++dir) {
                jb->pts_rho1[3 * k + dir] = op->R[3 * dir + 0] * r1[0] + op->R[3 * dir + 1] * r1[1] + op->R[3 * dir + 2] * r1[2];
            }
            continue;
        }
        if (!ao || !psi0) {
            jb->pts_owner[k] = AIM_ERR_NOMEM;
            continue;
        }
        if (aim_eval_ao_jet(jb->wfn, pt, 0, ao) != AIM_OK) {
            jb->pts_owner[k] = AIM_ERR_RANGE;
            continue;
        }
        double rho0 = 0.0;
        for (int32_t i = 0; i < jb->no; ++i) {
            const double *ci = jb->C_mo + (size_t)i * (size_t)jb->nao;
            double v = 0.0;
            for (int32_t mu = 0; mu < jb->nao; ++mu) v += ci[mu] * ao[mu];
            psi0[i] = v;
            rho0 += jb->occ * v * v;
        }
        jb->pts_rho0[k] = rho0;
        for (int dir = 0; dir < 3; ++dir) {
            const double *c1d = jb->C1_occ + (size_t)dir * (size_t)jb->no * (size_t)jb->nao;
            double rho1 = 0.0;
            for (int32_t i = 0; i < jb->no; ++i) {
                const double *c1i = c1d + (size_t)i * (size_t)jb->nao;
                double v1 = 0.0;
                for (int32_t mu = 0; mu < jb->nao; ++mu) v1 += c1i[mu] * ao[mu];
                rho1 += (2.0 * jb->occ) * psi0[i] * v1;
            }
            jb->pts_rho1[3 * k + dir] = rho1;
        }
    }
    free(psi0);
    free(ao);
}

/* The rotated values of the partner grids against direct evaluation at a few points of each: the largest relative
 * difference of rho0 and of the vector rho1. A partner grid whose points are all unusable is skipped. */
static double aim_rsp_elec_check_rotation(const aim_rsp_elec_grid_job *jb, int64_t n_per_center)
{
    double *ao = (double *)calloc((size_t)jb->nao, sizeof(double));
    double *psi0 = (double *)calloc((size_t)jb->no, sizeof(double));
    if (!ao || !psi0) { free(ao); free(psi0); return INFINITY; }
    double worst = 0.0;
    for (int32_t b = 0; b < jb->nb; ++b) {
        if (jb->sym_orb->site_rep[b] == b) continue;
        int n_checked = 0;
        for (int s = 0; s < 8 && n_checked < 4; ++s) {
            /* points spread over the grid of the atom: shells from the near-nuclear to the valence region */
            const int64_t rem = (int64_t)((double)(s + 1) / 9.0 * (double)n_per_center);
            const aim_int k = (aim_int)b * (aim_int)n_per_center + (aim_int)rem;
            if (jb->pts_owner[k] < 0 || !(jb->pts_w[k] > 0.0)) continue;
            const double *pt = jb->pts_xyz + 3 * k;
            if (aim_eval_ao_jet(jb->wfn, pt, 0, ao) != AIM_OK) {
                free(psi0); free(ao);
                return INFINITY;
            }
            double rho0 = 0.0;
            for (int32_t i = 0; i < jb->no; ++i) {
                const double *ci = jb->C_mo + (size_t)i * (size_t)jb->nao;
                double v = 0.0;
                for (int32_t mu = 0; mu < jb->nao; ++mu) v += ci[mu] * ao[mu];
                psi0[i] = v;
                rho0 += jb->occ * v * v;
            }
            double d0 = fabs(rho0 - jb->pts_rho0[k]) / (1e-6 + fabs(rho0));
            if (!(d0 <= worst)) worst = d0;
            double n1 = 0.0, dn = 0.0;
            for (int dir = 0; dir < 3; ++dir) {
                const double *c1d = jb->C1_occ + (size_t)dir * (size_t)jb->no * (size_t)jb->nao;
                double rho1 = 0.0;
                for (int32_t i = 0; i < jb->no; ++i) {
                    const double *c1i = c1d + (size_t)i * (size_t)jb->nao;
                    double v1 = 0.0;
                    for (int32_t mu = 0; mu < jb->nao; ++mu) v1 += c1i[mu] * ao[mu];
                    rho1 += (2.0 * jb->occ) * psi0[i] * v1;
                }
                n1 += rho1 * rho1;
                dn += (rho1 - jb->pts_rho1[3 * k + dir]) * (rho1 - jb->pts_rho1[3 * k + dir]);
            }
            const double d1 = sqrt(dn) / (1e-6 + sqrt(n1));
            if (!(d1 <= worst)) worst = d1;
            ++n_checked;
        }
    }
    free(ao); free(psi0);
    return worst;
}

static void aim_rsp_ortho_pair_basis(const double axis[3], double ex[3], double ey[3], double ez[3])
{
    double n = sqrt(axis[0] * axis[0] + axis[1] * axis[1] + axis[2] * axis[2]);
    ez[0] = axis[0] / n; ez[1] = axis[1] / n; ez[2] = axis[2] / n;
    double ax = fabs(ez[0]), ay = fabs(ez[1]), az = fabs(ez[2]);
    double trial[3] = {0.0, 0.0, 0.0};
    if (ax <= ay && ax <= az) trial[0] = 1.0;
    else if (ay <= az) trial[1] = 1.0;
    else trial[2] = 1.0;
    ex[0] = trial[1] * ez[2] - trial[2] * ez[1];
    ex[1] = trial[2] * ez[0] - trial[0] * ez[2];
    ex[2] = trial[0] * ez[1] - trial[1] * ez[0];
    double nx = sqrt(ex[0] * ex[0] + ex[1] * ex[1] + ex[2] * ex[2]);
    ex[0] /= nx; ex[1] /= nx; ex[2] /= nx;
    ey[0] = ez[1] * ex[2] - ez[2] * ex[1];
    ey[1] = ez[2] * ex[0] - ez[0] * ex[2];
    ey[2] = ez[0] * ex[1] - ez[1] * ex[0];
}

typedef struct aim_rsp_ias_pair_task {
    int32_t A;
    int32_t B;
    double  dAB;
    double  mid[3];
    double  ex[3];
    double  ey[3];
    double  ez[3];
} aim_rsp_ias_pair_task;

static int aim_rsp_ias_cross_bisect(
    const aim_basin_field *bf, const double orig[3], const double dir[3],
    int32_t A, int32_t B, double z_lo, double z_hi, double *z_out, int *sign_out, double *scr)
{
    const int n_scan = 24;
    double dz = (z_hi - z_lo) / (double)n_scan;
    int32_t prev_own = -1;
    double prev_z = z_lo;
    for (int s = 0; s <= n_scan; ++s) {
        double z = z_lo + (double)s * dz;
        double pt[3] = {orig[0] + z * dir[0], orig[1] + z * dir[1], orig[2] + z * dir[2]};
        int unl = 0;
        int32_t own = aim_basin_owner(bf, pt, 1e-7, scr, NULL, &unl, NULL);
        if (s > 0 && ((prev_own == A && own == B) || (prev_own == B && own == A))) {
            int32_t left_own = prev_own;
            double lo = prev_z, hi = z;
            for (int it = 0; it < 42; ++it) {
                double mid = 0.5 * (lo + hi);
                double pm[3] = {orig[0] + mid * dir[0], orig[1] + mid * dir[1], orig[2] + mid * dir[2]};
                int32_t mo = aim_basin_owner(bf, pm, 1e-10, scr, NULL, NULL, NULL);
                if (mo == left_own) lo = mid;
                else if (mo == (left_own == A ? B : A)) hi = mid;
                else return 0; /* Third basin intervened during bisection */
            }
            *z_out = 0.5 * (lo + hi);
            *sign_out = (left_own == A) ? 1 : -1;
            return 1;
        }
        prev_own = own;
        prev_z = z;
    }
    return 0;
}

/* Per-point scratch buffer avoids data races across contiguous parallel_for chunks. */
typedef struct aim_rsp_ias_pt_slot {
    double G;
    double dPhi[3];
    double x0_rho_dPhi[9]; /* x0[i] * dPhi[b] summed on ring; converts to (x0 - R_A) and (x0 - R_B) on reduction */
} aim_rsp_ias_pt_slot;

typedef struct aim_rsp_ias_slot_job {
    int32_t                n_pairs;
    int32_t                n_r;
    int32_t                n_pts_per_pair;
    double                 r_max;
    const double          *rad_u;
    const double          *rad_w;
    const int32_t         *ring_np;
    const int32_t         *ring_off;
    const aim_basin_field *bf0;
    const aim_wfn         *wfn;
    int32_t                nao;
    int32_t                no;
    double                 occ;
    const double          *C_mo;
    const double          *C1_occ;
    const aim_rsp_ias_pair_task *tasks;
    aim_rsp_ias_pt_slot   *slots;
    int32_t               *err_flag;
} aim_rsp_ias_slot_job;

enum { AIM_RSP_IAS_MAX_PATH = 512 };

typedef struct aim_rsp_ias_path_pt {
    double pos[3];
    double tang[3];
    double s;
} aim_rsp_ias_path_pt;

static int aim_rsp_eval_log_jet2_g1(
    const aim_rsp_ias_slot_job *jb, const double x[3], int need_g1,
    double *ao_buf, double *rho0_out, double g_ln[3], double H_ln[9], double g1_ln[3][3])
{
    if (aim_eval_ao_jet(jb->wfn, x, 2, ao_buf) != AIM_OK) return 0;
    const int32_t nao = jb->nao;
    const int32_t no = jb->no;
    const double occ = jb->occ;
    const double *c0 = ao_buf;
    const double *c1[3] = {
        ao_buf + 1u * (size_t)nao,
        ao_buf + 2u * (size_t)nao,
        ao_buf + 3u * (size_t)nao
    };
    const double *c2[6] = {
        ao_buf + 4u * (size_t)nao,
        ao_buf + 5u * (size_t)nao,
        ao_buf + 6u * (size_t)nao,
        ao_buf + 7u * (size_t)nao,
        ao_buf + 8u * (size_t)nao,
        ao_buf + 9u * (size_t)nao
    };

    double rho0 = 0.0, g0[3] = {0.0, 0.0, 0.0}, H0[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double rho1[3] = {0.0, 0.0, 0.0}, g1[3][3] = {{0.0}};

    for (int32_t i = 0; i < no; ++i) {
        const double *cm = jb->C_mo + (size_t)i * (size_t)nao;
        double p0 = 0.0, dp0[3] = {0.0, 0.0, 0.0}, h0[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        for (int32_t mu = 0; mu < nao; ++mu) {
            const double w = cm[mu];
            p0 += w * c0[mu];
            dp0[0] += w * c1[0][mu];
            dp0[1] += w * c1[1][mu];
            dp0[2] += w * c1[2][mu];
            for (int q = 0; q < 6; ++q) h0[q] += w * c2[q][mu];
        }
        rho0 += occ * p0 * p0;
        for (int a = 0; a < 3; ++a) g0[a] += 2.0 * occ * p0 * dp0[a];
        H0[0] += 2.0 * occ * (dp0[0] * dp0[0] + p0 * h0[0]);
        H0[1] += 2.0 * occ * (dp0[0] * dp0[1] + p0 * h0[1]);
        H0[2] += 2.0 * occ * (dp0[0] * dp0[2] + p0 * h0[2]);
        H0[3] += 2.0 * occ * (dp0[1] * dp0[1] + p0 * h0[3]);
        H0[4] += 2.0 * occ * (dp0[1] * dp0[2] + p0 * h0[4]);
        H0[5] += 2.0 * occ * (dp0[2] * dp0[2] + p0 * h0[5]);

        if (need_g1) {
            for (int b = 0; b < 3; ++b) {
                const double *c1i = jb->C1_occ + ((size_t)b * (size_t)no + (size_t)i) * (size_t)nao;
                double p1 = 0.0, dp1[3] = {0.0, 0.0, 0.0};
                for (int32_t mu = 0; mu < nao; ++mu) {
                    const double w1 = c1i[mu];
                    p1 += w1 * c0[mu];
                    dp1[0] += w1 * c1[0][mu];
                    dp1[1] += w1 * c1[1][mu];
                    dp1[2] += w1 * c1[2][mu];
                }
                rho1[b] += 2.0 * occ * p0 * p1;
                for (int a = 0; a < 3; ++a) g1[b][a] += 2.0 * occ * (dp0[a] * p1 + p0 * dp1[a]);
            }
        }
    }

    if (!(rho0 > 1e-290) || !isfinite(rho0)) return 0;
    *rho0_out = rho0;
    const double inv_r = 1.0 / rho0;
    for (int a = 0; a < 3; ++a) g_ln[a] = g0[a] * inv_r;
    static const int map2[3][3] = {{0, 1, 2}, {1, 3, 4}, {2, 4, 5}};
    for (int a = 0; a < 3; ++a) {
        for (int b = 0; b < 3; ++b) {
            H_ln[3 * a + b] = H0[map2[a][b]] * inv_r - g_ln[a] * g_ln[b];
        }
    }
    if (!aim_all_finite(g_ln, 3) || !aim_all_finite(H_ln, 9)) return 0;
    if (need_g1) {
        for (int b = 0; b < 3; ++b) {
            const double r1_r = rho1[b] * inv_r;
            for (int a = 0; a < 3; ++a) g1_ln[b][a] = g1[b][a] * inv_r - r1_r * g_ln[a];
            if (!aim_all_finite(g1_ln[b], 3)) return 0;
        }
    }
    return 1;
}

typedef struct aim_rsp_ias_fwd_ctx {
    const aim_rsp_ias_slot_job *jb;
    double                     *ao_buf;
} aim_rsp_ias_fwd_ctx;

static int32_t aim_rsp_ias_fwd_rhs(void *user, const double *y, double *dy_out, double *aux_out)
{
    const aim_rsp_ias_fwd_ctx *fc = (const aim_rsp_ias_fwd_ctx *)user;
    double rho0 = 0.0, g_ln[3], H_ln[9];
    if (!aim_rsp_eval_log_jet2_g1(fc->jb, y, 0, fc->ao_buf, &rho0, g_ln, H_ln, NULL)) return AIM_ERR_CONVERGE;
    double gn = sqrt(g_ln[0] * g_ln[0] + g_ln[1] * g_ln[1] + g_ln[2] * g_ln[2]);
    if (!(gn > 1e-14) || !isfinite(gn)) return AIM_ERR_CONVERGE;
    dy_out[0] = g_ln[0] / gn;
    dy_out[1] = g_ln[1] / gn;
    dy_out[2] = g_ln[2] / gn;
    if (aux_out) *aux_out = gn;
    return AIM_OK;
}

static int32_t aim_rsp_ias_fwd_jac(
    void *user, const double *y, const double *dy, double *jac_rowmajor, double *norm_out)
{
    (void)dy;
    const aim_rsp_ias_fwd_ctx *fc = (const aim_rsp_ias_fwd_ctx *)user;
    double rho0 = 0.0, g_ln[3], H_ln[9];
    if (!aim_rsp_eval_log_jet2_g1(fc->jb, y, 0, fc->ao_buf, &rho0, g_ln, H_ln, NULL)) return AIM_ERR_CONVERGE;
    return aim_ode3_unit_jacobian(g_ln, H_ln, 1, 1e-14, (double (*)[3])jac_rowmajor, norm_out);
}

typedef struct aim_rsp_ias_bwd_ctx {
    const aim_rsp_ias_slot_job *jb;
    const aim_rsp_ias_path_pt  *path;
    int32_t                     n_pts;
    double                      s_end;
    double                     *ao_buf;
} aim_rsp_ias_bwd_ctx;

static void aim_rsp_ias_eval_hermite(
    const aim_rsp_ias_bwd_ctx *bc, double s, double r_out[3])
{
    if (s <= bc->path[0].s) {
        memcpy(r_out, bc->path[0].pos, 3u * sizeof(double));
        return;
    }
    if (s >= bc->s_end || bc->n_pts < 2) {
        memcpy(r_out, bc->path[bc->n_pts - 1].pos, 3u * sizeof(double));
        return;
    }
    int32_t lo = 0, hi = bc->n_pts - 1;
    while (lo + 1 < hi) {
        int32_t mid = lo + (hi - lo) / 2;
        if (bc->path[mid].s <= s) lo = mid;
        else hi = mid;
    }
    const aim_rsp_ias_path_pt *p0 = &bc->path[lo];
    const aim_rsp_ias_path_pt *p1 = &bc->path[hi];
    double ds = p1->s - p0->s;
    if (!(ds > 1e-14)) {
        memcpy(r_out, p0->pos, 3u * sizeof(double));
        return;
    }
    double u = (s - p0->s) / ds;
    double u2 = u * u, om = 1.0 - u, om2 = om * om;
    double h00 = (1.0 + 2.0 * u) * om2;
    double h10 = u * om2;
    double h01 = u2 * (3.0 - 2.0 * u);
    double h11 = -u2 * om;
    for (int i = 0; i < 3; ++i) {
        r_out[i] = h00 * p0->pos[i] + h10 * ds * p0->tang[i]
                 + h01 * p1->pos[i] + h11 * ds * p1->tang[i];
    }
}

static int32_t aim_rsp_ias_bwd_rhs(void *user, const double *y, double *dy_out, double *aux_out)
{
    (void)aux_out;
    const aim_rsp_ias_bwd_ctx *bc = (const aim_rsp_ias_bwd_ctx *)user;
    double s = bc->s_end - y[6];
    if (s < 0.0) s = 0.0;
    if (s > bc->s_end) s = bc->s_end;
    double r[3];
    aim_rsp_ias_eval_hermite(bc, s, r);
    double rho0 = 0.0, g_ln[3], H_ln[9], g1_ln[3][3];
    if (!aim_rsp_eval_log_jet2_g1(bc->jb, r, 1, bc->ao_buf, &rho0, g_ln, H_ln, g1_ln)) return AIM_ERR_CONVERGE;
    double gn = sqrt(g_ln[0] * g_ln[0] + g_ln[1] * g_ln[1] + g_ln[2] * g_ln[2]);
    dy_out[6] = 1.0;
    if (!(gn > 1e-6)) {
        for (int k = 0; k < 6; ++k) dy_out[k] = 0.0;
        return AIM_OK;
    }
    double nrm = sqrt(y[0] * y[0] + y[1] * y[1] + y[2] * y[2]);
    if (!(nrm > 1e-14)) return AIM_ERR_CONVERGE;
    double u[3] = {y[0] / nrm, y[1] / nrm, y[2] / nrm};
    double Hu[3] = {
        H_ln[0] * u[0] + H_ln[1] * u[1] + H_ln[2] * u[2],
        H_ln[3] * u[0] + H_ln[4] * u[1] + H_ln[5] * u[2],
        H_ln[6] * u[0] + H_ln[7] * u[1] + H_ln[8] * u[2]
    };
    double kappa = u[0] * Hu[0] + u[1] * Hu[1] + u[2] * Hu[2];
    double inv_gn = 1.0 / gn;
    for (int a = 0; a < 3; ++a) dy_out[a] = (Hu[a] - kappa * u[a]) * inv_gn;
    for (int b = 0; b < 3; ++b) {
        double g1_proj = u[0] * g1_ln[b][0] + u[1] * g1_ln[b][1] + u[2] * g1_ln[b][2];
        dy_out[3 + b] = (-kappa * y[3 + b] - g1_proj) * inv_gn;
    }
    return AIM_OK;
}

static int aim_rsp_ias_bcp_and_transport(
    const aim_rsp_ias_slot_job *jb, const aim_rsp_ias_pair_task *t, const double x0[3], int sgn,
    aim_rsp_ias_path_pt *path, double *ao_buf, double *nz_abs_out, double q0_out[3])
{
    double rho0 = 0.0, g_ln[3], H_ln[9];
    if (!aim_rsp_eval_log_jet2_g1(jb, x0, 0, ao_buf, &rho0, g_ln, H_ln, NULL)) return 0;
    double cur[3] = {x0[0], x0[1], x0[2]};
    double gn_init = sqrt(g_ln[0] * g_ln[0] + g_ln[1] * g_ln[1] + g_ln[2] * g_ln[2]);
    double s_cur = 0.0;
    int32_t k_cnt = 0;
    path[k_cnt].pos[0] = cur[0]; path[k_cnt].pos[1] = cur[1]; path[k_cnt].pos[2] = cur[2];
    if (gn_init > 1e-14) {
        path[k_cnt].tang[0] = g_ln[0] / gn_init;
        path[k_cnt].tang[1] = g_ln[1] / gn_init;
        path[k_cnt].tang[2] = g_ln[2] / gn_init;
    } else {
        path[k_cnt].tang[0] = path[k_cnt].tang[1] = path[k_cnt].tang[2] = 0.0;
    }
    path[k_cnt].s = 0.0;
    ++k_cnt;

    double g_min = gn_init;
    int32_t k_min = 0;
    double ra[3] = {t->mid[0] - 0.5 * t->dAB * t->ez[0], t->mid[1] - 0.5 * t->dAB * t->ez[1], t->mid[2] - 0.5 * t->dAB * t->ez[2]};
    double rb[3] = {t->mid[0] + 0.5 * t->dAB * t->ez[0], t->mid[1] + 0.5 * t->dAB * t->ez[1], t->mid[2] + 0.5 * t->dAB * t->ez[2]};
    const double s_limit = fmax(12.0, 4.0 * t->dAB);
    const double att_guard = 0.08 * t->dAB;

    if (gn_init > 1e-6) {
        aim_rsp_ias_fwd_ctx fc = {jb, ao_buf};
        double dy[3] = {path[0].tang[0], path[0].tang[1], path[0].tang[2]};
        double h = fmin(0.08, 0.08 * t->dAB);
        int32_t rej = 0, rleft = 0;
        for (int32_t step = 0; step < AIM_RSP_IAS_MAX_PATH - 2 && s_cur < s_limit; ++step) {
            double acc = 0.0;
            if (aim_oden_advance_step(3, aim_rsp_ias_fwd_rhs, aim_rsp_ias_fwd_jac, &fc,
                                      1e-9, 1e-9, 1e-6, 0.25, 3, 2.0, 3,
                                      cur, dy, &h, &rej, &rleft, NULL, &acc, NULL) != AIM_OK ||
                !(acc > 0.0)) {
                break;
            }
            s_cur += acc;
            if (!aim_rsp_eval_log_jet2_g1(jb, cur, 0, ao_buf, &rho0, g_ln, H_ln, NULL)) break;
            double gn = sqrt(g_ln[0] * g_ln[0] + g_ln[1] * g_ln[1] + g_ln[2] * g_ln[2]);
            double dyn = sqrt(dy[0] * dy[0] + dy[1] * dy[1] + dy[2] * dy[2]);
            if (dyn > 1e-14) { dy[0] /= dyn; dy[1] /= dyn; dy[2] /= dyn; }
            path[k_cnt].pos[0] = cur[0]; path[k_cnt].pos[1] = cur[1]; path[k_cnt].pos[2] = cur[2];
            path[k_cnt].tang[0] = dy[0]; path[k_cnt].tang[1] = dy[1]; path[k_cnt].tang[2] = dy[2];
            path[k_cnt].s = s_cur;
            ++k_cnt;

            if (gn < g_min) { g_min = gn; k_min = k_cnt - 1; }
            if (gn < 1e-6) break;
            if (step >= 3 && gn > 1.25 * g_min && g_min < 0.75 * gn_init) break;
            double da = sqrt((cur[0] - ra[0]) * (cur[0] - ra[0]) + (cur[1] - ra[1]) * (cur[1] - ra[1]) + (cur[2] - ra[2]) * (cur[2] - ra[2]));
            double db = sqrt((cur[0] - rb[0]) * (cur[0] - rb[0]) + (cur[1] - rb[1]) * (cur[1] - rb[1]) + (cur[2] - rb[2]) * (cur[2] - rb[2]));
            if (da < att_guard || db < att_guard) break;
        }
    }

    int32_t k_end = k_min;
    double rc_pt[3] = {path[k_end].pos[0], path[k_end].pos[1], path[k_end].pos[2]};
    double g1_rc[3][3], evals[3], evecs[9];
    int bcp_ok = 0;
    for (int it = 0; it < 28; ++it) {
        if (!aim_rsp_eval_log_jet2_g1(jb, rc_pt, 0, ao_buf, &rho0, g_ln, H_ln, NULL)) break;
        double gn = sqrt(g_ln[0] * g_ln[0] + g_ln[1] * g_ln[1] + g_ln[2] * g_ln[2]);
        if (gn < 1e-11) { bcp_ok = 1; break; }
        double step3[3];
        if (!aim_newton_step3(H_ln, g_ln, step3)) break;
        double sn = sqrt(step3[0] * step3[0] + step3[1] * step3[1] + step3[2] * step3[2]);
        double cap = 0.25 * fmin(1.0, t->dAB);
        if (sn > cap) {
            double sc = cap / sn;
            step3[0] *= sc; step3[1] *= sc; step3[2] *= sc;
        }
        double alpha = 1.0, next_pt[3];
        int accepted = 0;
        for (int ls = 0; ls < 8; ++ls) {
            next_pt[0] = rc_pt[0] + alpha * step3[0];
            next_pt[1] = rc_pt[1] + alpha * step3[1];
            next_pt[2] = rc_pt[2] + alpha * step3[2];
            double g_try[3], H_try[9], r_try = 0.0;
            if (aim_rsp_eval_log_jet2_g1(jb, next_pt, 0, ao_buf, &r_try, g_try, H_try, NULL)) {
                double gtn = sqrt(g_try[0] * g_try[0] + g_try[1] * g_try[1] + g_try[2] * g_try[2]);
                if (gtn < gn) {
                    memcpy(rc_pt, next_pt, 3u * sizeof(double));
                    accepted = 1;
                    break;
                }
            }
            alpha *= 0.5;
        }
        if (!accepted) break;
    }
    if (!bcp_ok) {
        if (aim_rsp_eval_log_jet2_g1(jb, rc_pt, 0, ao_buf, &rho0, g_ln, H_ln, NULL)) {
            double gn = sqrt(g_ln[0] * g_ln[0] + g_ln[1] * g_ln[1] + g_ln[2] * g_ln[2]);
            if (gn < 1e-8) bcp_ok = 1;
        }
    }
    if (!bcp_ok) return 0;

    if (!aim_rsp_eval_log_jet2_g1(jb, rc_pt, 1, ao_buf, &rho0, g_ln, H_ln, g1_rc)) return 0;
    aim_jacobi_sym(3, H_ln, evals, evecs);
    int n_pos = 0, pos_col = -1;
    for (int col = 0; col < 3; ++col) {
        if (evals[col] > 1e-10) { ++n_pos; pos_col = col; }
    }
    if (n_pos != 1 || pos_col < 0) return 0;

    const double lam_pos = evals[pos_col];
    double y[7] = {
        evecs[0 * 3 + pos_col], evecs[1 * 3 + pos_col], evecs[2 * 3 + pos_col],
        0.0, 0.0, 0.0, 0.0
    };
    double un = sqrt(y[0] * y[0] + y[1] * y[1] + y[2] * y[2]);
    if (!(un > 1e-14)) return 0;
    y[0] /= un; y[1] /= un; y[2] /= un;
    for (int b = 0; b < 3; ++b) {
        y[3 + b] = -(y[0] * g1_rc[b][0] + y[1] * g1_rc[b][1] + y[2] * g1_rc[b][2]) / lam_pos;
    }

    int32_t n_bwd = k_end + 1;
    double drc = sqrt((rc_pt[0] - path[k_end].pos[0]) * (rc_pt[0] - path[k_end].pos[0])
                    + (rc_pt[1] - path[k_end].pos[1]) * (rc_pt[1] - path[k_end].pos[1])
                    + (rc_pt[2] - path[k_end].pos[2]) * (rc_pt[2] - path[k_end].pos[2]));
    if (drc > 1e-5 && drc <= 0.25 * t->dAB && n_bwd < AIM_RSP_IAS_MAX_PATH) {
        path[n_bwd].pos[0] = rc_pt[0]; path[n_bwd].pos[1] = rc_pt[1]; path[n_bwd].pos[2] = rc_pt[2];
        path[n_bwd].tang[0] = (rc_pt[0] - path[k_end].pos[0]) / drc;
        path[n_bwd].tang[1] = (rc_pt[1] - path[k_end].pos[1]) / drc;
        path[n_bwd].tang[2] = (rc_pt[2] - path[k_end].pos[2]) / drc;
        path[n_bwd].s = path[k_end].s + drc;
        ++n_bwd;
    }
    const double s_end = path[n_bwd - 1].s;

    if (s_end > 1e-6) {
        aim_rsp_ias_bwd_ctx bc = {jb, path, n_bwd, s_end, ao_buf};
        double dy[7];
        if (aim_rsp_ias_bwd_rhs(&bc, y, dy, NULL) != AIM_OK) return 0;
        double h = fmin(0.05, s_end);
        int32_t rej = 0, rleft = 0;
        for (int32_t seg = n_bwd - 2; seg >= 0; --seg) {
            double sigma_target = s_end - path[seg].s;
            for (int32_t step = 0; step < 512 && y[6] < sigma_target - 1e-12 * fmax(1.0, s_end); ++step) {
                double rem = sigma_target - y[6];
                double h_min = fmin(1e-8, 0.25 * rem);
                double h_try = fmin(h, rem), acc = 0.0;
                const double prev_h = h;
                if (aim_oden_advance_step(7, aim_rsp_ias_bwd_rhs, NULL, &bc,
                                          1e-7, 1e-6, h_min, rem, 3, 2.0, 3,
                                          y, dy, &h_try, &rej, &rleft, NULL, &acc, NULL) != AIM_OK) {
                    return 0;
                }
                double nn = sqrt(y[0] * y[0] + y[1] * y[1] + y[2] * y[2]);
                if (!(nn > 1e-14)) return 0;
                y[0] /= nn; y[1] /= nn; y[2] /= nn;
                if (aim_rsp_ias_bwd_rhs(&bc, y, dy, NULL) != AIM_OK) return 0;
                h = (prev_h > rem && fabs(acc - rem) <= 1e-13 * fmax(1.0, rem)) ? prev_h : h_try;
            }
        }
    }

    double ndez = y[0] * t->ez[0] + y[1] * t->ez[1] + y[2] * t->ez[2];
    if ((double)sgn * ndez < 0.0) {
        for (int k = 0; k < 6; ++k) y[k] = -y[k];
        ndez = -ndez;
    }
    *nz_abs_out = fmax(fabs(ndez), 1e-6);
    q0_out[0] = y[3]; q0_out[1] = y[4]; q0_out[2] = y[5];
    return aim_all_finite(q0_out, 3) && isfinite(*nz_abs_out);
}

typedef struct aim_rsp_ias_probe_ctx {
    const aim_basin_field       *bf0;
    int32_t                      n_pairs;
    const aim_rsp_ias_pair_task *tasks;
    double                       r_max;
} aim_rsp_ias_probe_ctx;

static int32_t aim_rsp_ias_rad_probe_fn(double u, double *f_out, void *user)
{
    const aim_rsp_ias_probe_ctx *pc = (const aim_rsp_ias_probe_ctx *)user;
    double scr_st[256];
    const aim_int n_scr = (pc->bf0->n_scratch > 0) ? pc->bf0->n_scratch : 64;
    double *scr = (n_scr <= 256) ? scr_st : (double *)malloc((size_t)n_scr * sizeof(double));
    if (!scr) return AIM_ERR_NOMEM;
    const double r_perp = pc->r_max * (0.25 * u + 0.75 * u * u);
    const double dr_du = pc->r_max * (0.25 + 1.5 * u);
    double sum = 0.0;
    const int32_t np_probe = (pc->n_pairs < 8) ? pc->n_pairs : 8;
    for (int32_t p = 0; p < np_probe; ++p) {
        const aim_rsp_ias_pair_task *t = &pc->tasks[p];
        const double pt[3] = {
            t->mid[0] + r_perp * t->ex[0],
            t->mid[1] + r_perp * t->ex[1],
            t->mid[2] + r_perp * t->ex[2]
        };
        const double rho = pc->bf0->density(pc->bf0->user, pt, scr);
        if (isfinite(rho) && rho > 0.0) sum += rho;
    }
    if (scr != scr_st) free(scr);
    f_out[0] = r_perp * dr_du * sum;
    return AIM_OK;
}

static void aim_rsp_ias_slot_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    aim_rsp_ias_slot_job *jb = (aim_rsp_ias_slot_job *)arg;
    double *scr = malloc((size_t)jb->bf0->n_scratch * sizeof(double));
    double *ao_buf = malloc(10u * (size_t)jb->nao * sizeof(double));
    aim_rsp_ias_path_pt *path = malloc((size_t)AIM_RSP_IAS_MAX_PATH * sizeof(*path));
    if (!scr || !ao_buf || !path) {
        free(scr); free(ao_buf); free(path);
        *jb->err_flag = 1;
        return;
    }
    const int32_t n_pts_per_pair = jb->n_pts_per_pair;

    for (aim_int idx = begin; idx < end; ++idx) {
        int32_t p = (int32_t)(idx / n_pts_per_pair);
        int32_t rem = (int32_t)(idx % n_pts_per_pair);
        int32_t lo_r = 0, hi_r = jb->n_r;
        while (lo_r + 1 < hi_r) {
            int32_t mid_r = lo_r + (hi_r - lo_r) / 2;
            if (jb->ring_off[mid_r] <= rem) lo_r = mid_r;
            else hi_r = mid_r;
        }
        int32_t ir = lo_r;
        int32_t ip = rem - jb->ring_off[ir];
        int32_t rnp = jb->ring_np[ir];
        double dphi = AIM_TWO_PI / (double)rnp;
        const aim_rsp_ias_pair_task *t = &jb->tasks[p];
        aim_rsp_ias_pt_slot *sl = &jb->slots[idx];
        memset(sl, 0, sizeof(*sl));

        double u = jb->rad_u[ir];
        double r_perp = jb->r_max * (0.25 * u + 0.75 * u * u);
        double dr_du = jb->r_max * (0.25 + 1.5 * u);
        double w_disk = r_perp * jb->rad_w[ir] * dr_du * dphi;
        double ang = ((double)ip + 0.5) * dphi;
        double ca = cos(ang), sa = sin(ang);
        double orig[3] = {
            t->mid[0] + r_perp * (ca * t->ex[0] + sa * t->ey[0]),
            t->mid[1] + r_perp * (ca * t->ex[1] + sa * t->ey[1]),
            t->mid[2] + r_perp * (ca * t->ex[2] + sa * t->ey[2])
        };
        double span_f = (r_perp > 0.35 * t->dAB) ? 0.65 : 0.48;
        double z0 = 0.0;
        int sgn = 1;
        if (!aim_rsp_ias_cross_bisect(jb->bf0, orig, t->ez, t->A, t->B,
                                      -span_f * t->dAB, +span_f * t->dAB, &z0, &sgn, scr)) {
            continue;
        }
        double x0[3] = {
            orig[0] + z0 * t->ez[0],
            orig[1] + z0 * t->ez[1],
            orig[2] + z0 * t->ez[2]
        };
        double rho0 = jb->bf0->density(jb->bf0->user, x0, scr);
        if (!(rho0 > 1e-24)) continue;

        double nz_abs = 1.0, q0[3] = {0.0, 0.0, 0.0};
        if (aim_rsp_ias_bcp_and_transport(jb, t, x0, sgn, path, ao_buf, &nz_abs, q0)) {
            sl->G = (rho0 / (t->dAB * nz_abs)) * w_disk;
            for (int b = 0; b < 3; ++b) {
                double dphi_b = (q0[b] / nz_abs) * w_disk * rho0;
                sl->dPhi[b] = dphi_b;
                for (int i = 0; i < 3; ++i) sl->x0_rho_dPhi[3 * i + b] = x0[i] * dphi_b;
            }
        } else {
            sl->G = (rho0 / t->dAB) * w_disk;
        }
    }
    free(path);
    free(ao_buf);
    free(scr);
}

/* The phases of the response, for the progress observer of the context (phase "response", of 8 steps; silent when none is set). */
#if defined(__GNUC__) || defined(__clang__)
__attribute__((format(printf, 3, 4)))
#endif
static void aim_rsp_note(aim_ctx *ctx, int32_t step, const char *fmt, ...)
{
    if (!ctx || !ctx->progress_fn) return;
    char buf[160];
    va_list ap;
    va_start(ap, fmt);
    (void)vsnprintf(buf, sizeof(buf), fmt, ap);
    va_end(ap);
    aim_report_progress(ctx, "response", (double)step / 8.0, step, 8, buf);
}

int32_t aim_eval_electric_response(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t max_basins,
    aim_electric_basin_result *basins_out,
    double *ias_conductance_out,
    aim_electric_response_report *rep_out)
{
    if (!wfn || wfn->n_atoms <= 0 || wfn->nao <= 0 || (basins_out && max_basins < 1)) return AIM_ERR_ARG;

    aim_wfn *owned_response = NULL;
    const aim_wfn *resp_wfn = wfn;
    int32_t rc = aim_rsp_recontract_wfx_response_basis(wfn, &owned_response, &resp_wfn);
    if (rc != AIM_OK) return rc;

    int32_t nat = resp_wfn->n_atoms, nao = resp_wfn->nao;
    int32_t n_r = 0;

    double coc[3] = {0.0, 0.0, 0.0};
    aim_rsp_center_of_charge(resp_wfn, coc);

    size_t nn = (size_t)nao * (size_t)nao;
    double *C_mo = calloc(nn, sizeof(double));
    double *C1_occ = calloc(3u * nn, sizeof(double));
    double *D1 = calloc(3u * nn, sizeof(double));
    if (!C_mo || !C1_occ || !D1) {
        free(C_mo); free(C1_occ); free(D1); aim_wfn_destroy(owned_response);
        return AIM_ERR_NOMEM;
    }

    double mu_mol[3] = {0.0}, alpha_mol[9] = {0.0}, min_curv = NAN, occ_val = 2.0;
    int32_t n_neg = 0, no = 0;
    aim_rsp_null_mode null_mode;
    aim_rsp_note(ctx, 0, "CPHF: start (%d AOs, %d atoms)", (int)nao, (int)nat);
    rc = aim_rsp_electric_cphf(ctx, resp_wfn, coc, C_mo, C1_occ, D1, mu_mol, alpha_mol,
                               &min_curv, &n_neg, &no, &occ_val, &null_mode);
    aim_rsp_note(ctx, 1, "CPHF: done rc=%d", (int)rc);
    if (rc != AIM_OK) {
        if (rc == AIM_ERR_PRECISION && rep_out && null_mode.occupied >= 0) {
            memset(rep_out, 0, sizeof(*rep_out));
            rep_out->n_atoms = nat;
            rep_out->smallest_rotation_curvature_ha = min_curv;
            rep_out->null_mode_occupied = null_mode.occupied;
            rep_out->null_mode_virtual = null_mode.virt;
            rep_out->null_mode_eigenvalue_ha = null_mode.eigenvalue;
            rep_out->null_mode_ratio = null_mode.ratio;
        }
        free(C_mo); free(C1_occ); free(D1); aim_wfn_destroy(owned_response);
        return rc;
    }

    /* 1. Discover nuclear + NNA attractors */
    int32_t max_cps = 256 + 16 * nat;
    aim_cp *cps = calloc((size_t)max_cps, sizeof(aim_cp));
    aim_cp_search_report cp_rep;
    memset(&cp_rep, 0, sizeof(cp_rep));
    if (!cps) {
        free(C_mo); free(C1_occ); free(D1); aim_wfn_destroy(owned_response);
        return AIM_ERR_NOMEM;
    }
    aim_rsp_note(ctx, 1, "attractors: critical-point search, start");
    int32_t src_rc = aim_search_critical_points(ctx, resp_wfn, NULL, max_cps, cps, &cp_rep);
    aim_rsp_note(ctx, 2, "attractors: critical-point search done rc=%d, %d points", (int)src_rc, (int)cp_rep.n_written);
    if (src_rc != AIM_OK && src_rc != AIM_ERR_CONVERGE) {
        free(cps); free(C_mo); free(C1_occ); free(D1); aim_wfn_destroy(owned_response);
        return src_rc;
    }

    const double capture_bohr = aim_ctx_param_f64_or(ctx, "cp.atom_capture_bohr", 0.3);
    int32_t nb_cap = nat + cp_rep.n_written;
    double *attr_xyz = calloc(3u * (size_t)nb_cap, sizeof(double));
    double *basin_centers = calloc(3u * (size_t)nb_cap, sizeof(double));
    double *attr_cap = calloc((size_t)nb_cap, sizeof(double));
    double *attr_weight = calloc((size_t)nb_cap, sizeof(double));
    int32_t *basin_atom = calloc((size_t)nb_cap, sizeof(int32_t));
    double *basin_Z = calloc((size_t)nb_cap, sizeof(double));
    unsigned char *cp_used = calloc((size_t)(cp_rep.n_written > 0 ? cp_rep.n_written : 1), 1);
    if (!attr_xyz || !basin_centers || !attr_cap || !attr_weight || !basin_atom || !basin_Z || !cp_used) {
        free(cps); free(attr_xyz); free(basin_centers); free(attr_cap); free(attr_weight);
        free(basin_atom); free(basin_Z); free(cp_used);
        free(C_mo); free(C1_occ); free(D1); aim_wfn_destroy(owned_response);
        return AIM_ERR_NOMEM;
    }

    int32_t nb = 0;
    for (int32_t k = 0; k < nat; ++k) {
        int32_t best_j = -1;
        double best_d2 = capture_bohr * capture_bohr;
        for (int32_t j = 0; j < cp_rep.n_written; ++j) {
            if (cps[j].type != AIM_CP_ATTRACTOR) continue;
            double dx = cps[j].xyz[0] - resp_wfn->atom_xyz[3 * k + 0];
            double dy = cps[j].xyz[1] - resp_wfn->atom_xyz[3 * k + 1];
            double dz = cps[j].xyz[2] - resp_wfn->atom_xyz[3 * k + 2];
            double d2 = dx * dx + dy * dy + dz * dz;
            if (d2 < best_d2) { best_d2 = d2; best_j = j; }
        }
        if (best_j >= 0) {
            cp_used[best_j] = 1;
            memcpy(attr_xyz + 3u * (size_t)nb, cps[best_j].xyz, 3u * sizeof(double));
            memcpy(basin_centers + 3u * (size_t)nb, resp_wfn->atom_xyz + 3u * (size_t)k, 3u * sizeof(double));
            basin_atom[nb] = k;
            basin_Z[nb] = resp_wfn->atomic_Z[k];
            attr_weight[nb] = fmax(resp_wfn->atomic_Z[k], 1.0);
            ++nb;
        }
    }
    for (int32_t j = 0; j < cp_rep.n_written; ++j) {
        if (cps[j].type != AIM_CP_ATTRACTOR || cp_used[j]) continue;
        memcpy(attr_xyz + 3u * (size_t)nb, cps[j].xyz, 3u * sizeof(double));
        memcpy(basin_centers + 3u * (size_t)nb, cps[j].xyz, 3u * sizeof(double));
        basin_atom[nb] = -1;
        basin_Z[nb] = 0.0;
        attr_weight[nb] = 1.0;
        ++nb;
    }
    free(cp_used);

    int32_t n_nna = 0;
    for (int32_t b = 0; b < nb; ++b) if (basin_atom[b] < 0) ++n_nna;

    if (nb == 0 || ((basins_out || ias_conductance_out) && max_basins < nb)) {
        rc = (nb == 0) ? AIM_ERR_CONVERGE : AIM_ERR_RANGE;
        free(cps); free(attr_xyz); free(basin_centers); free(attr_cap); free(attr_weight);
        free(basin_atom); free(basin_Z);
        free(C_mo); free(C1_occ); free(D1); aim_wfn_destroy(owned_response);
        return rc;
    }

    double min_att = 1.0;
    for (int32_t a = 0; a < nb; ++a) {
        double nn_att = 1e30, nn_sad = 1e30;
        for (int32_t b = 0; b < nb; ++b) {
            if (a == b) continue;
            double dx = attr_xyz[3 * a + 0] - attr_xyz[3 * b + 0];
            double dy = attr_xyz[3 * a + 1] - attr_xyz[3 * b + 1];
            double dz = attr_xyz[3 * a + 2] - attr_xyz[3 * b + 2];
            double d = sqrt(dx * dx + dy * dy + dz * dz);
            if (d < nn_att) nn_att = d;
        }
        for (int32_t j = 0; j < cp_rep.n_written; ++j) {
            if (cps[j].type == AIM_CP_ATTRACTOR) continue;
            double dx = attr_xyz[3 * a + 0] - cps[j].xyz[0];
            double dy = attr_xyz[3 * a + 1] - cps[j].xyz[1];
            double dz = attr_xyz[3 * a + 2] - cps[j].xyz[2];
            double d = sqrt(dx * dx + dy * dy + dz * dz);
            if (d < nn_sad) nn_sad = d;
        }
        if (nn_att < min_att) min_att = nn_att;
        double u = min_att < 1.0 ? min_att : 1.0;
        double r = 0.12 * nn_att;
        double rmax = 0.04 * u, rmin = 0.008 * u;
        if (r > rmax) r = rmax;
        if (r < rmin) r = rmin;
        if (0.1 * nn_sad < r) r = 0.1 * nn_sad;
        attr_cap[a] = r;
    }
    free(cps);

    /* 2. Build shared Gaussian group map for fast log-density basin tracing */
    int32_t n_terms = resp_wfn->ao_term_off[nao];
    int32_t *group = calloc((size_t)(n_terms > 0 ? n_terms : 1), sizeof(int32_t));
    int32_t *lead = calloc((size_t)(n_terms > 0 ? n_terms : 1), sizeof(int32_t));
    if (!group || !lead) {
        free(group); free(lead);
        free(attr_xyz); free(basin_centers); free(attr_cap); free(attr_weight);
        free(basin_atom); free(basin_Z);
        free(C_mo); free(C1_occ); free(D1); aim_wfn_destroy(owned_response);
        return AIM_ERR_NOMEM;
    }
    int32_t n_group = 0;
    for (int32_t i = 0; i < n_terms; ++i) {
        const aim_prim_term *t = &resp_wfn->terms[i];
        int32_t k = 0;
        for (; k < n_group; ++k) {
            const aim_prim_term *s = &resp_wfn->terms[lead[k]];
            if (s->alpha == t->alpha && s->center[0] == t->center[0] &&
                s->center[1] == t->center[1] && s->center[2] == t->center[2]) break;
        }
        if (k == n_group) lead[n_group++] = i;
        group[i] = k;
    }
    int32_t support_status = aim_logdensity_mark_active_groups(resp_wfn, group, lead, n_group);
    if (support_status != AIM_OK) {
        free(group); free(lead);
        free(attr_xyz); free(basin_centers); free(attr_cap); free(attr_weight);
        free(basin_atom); free(basin_Z);
        free(C_mo); free(C1_occ); free(D1); aim_wfn_destroy(owned_response);
        return support_status;
    }

    aim_rsp_log_ctx lc0 = {resp_wfn, group, lead, n_group};
    aim_basin_field bf0;
    memset(&bf0, 0, sizeof(bf0));
    aim_int jet_scr = (aim_int)10 * (aim_int)nao + 64;
    aim_int lnr_scr = (aim_int)4 * (aim_int)nao + (aim_int)n_group + 64;
    bf0.user = &lc0;
    bf0.n_scratch = jet_scr > lnr_scr ? jet_scr : lnr_scr;
    bf0.log_density = aim_rsp_log_density_cb;
    bf0.log_hessian = aim_rsp_log_hessian_cb;
    bf0.density = aim_rsp_density_cb;
    bf0.n_attr = nb;
    bf0.attr_xyz = attr_xyz;
    bf0.attr_cap = attr_cap;
    bf0.attr_weight = attr_weight;
    bf0.n_center = nb;
    bf0.center_xyz = basin_centers;

    if (nb > 1) {
        int32_t cap_rc = aim_basin_fit_capture(&bf0, attr_cap);
        if (cap_rc < 0) rc = cap_rc;
    }

    /* 3. Analytic first-order IAS normal-velocity transport along unperturbed separatrix */

    /* 4. Multi-center 3D Becke grid cubature for bulk integrals */
    aim_int tot_pts = 0;
    double *rad_r = NULL, *rad_w = NULL, *ang_d3 = NULL, *ang_w = NULL;
    double *pts_xyz = NULL, *pts_w = NULL, *pts_rho0 = NULL, *pts_rho1 = NULL;
    int32_t *pts_owner = NULL;
    aim_sym_group sym_grp;
    aim_sym_orbits sym_orb;
    memset(&sym_grp, 0, sizeof(sym_grp));
    memset(&sym_orb, 0, sizeof(sym_orb));
    int32_t *basin_perm = NULL;
    int have_sym = 0;
    if (rc == AIM_OK && nb > 1 &&
        aim_sym_get_wfn(ctx, resp_wfn, &sym_grp) == AIM_OK && sym_grp.n_ops > 1 &&
        aim_sym_build_orbits(&sym_grp, nb, attr_xyz, 0.0, &sym_orb) == AIM_OK &&
        sym_orb.n_orbits < nb) {
        basin_perm = aim_rsp_build_site_perm(&sym_grp, nb, attr_xyz);
        if (basin_perm) have_sym = 1;
    }

    int32_t n_ang = 0;
    if (rc == AIM_OK) {
        rc = aim_quad_build_multicenter_grid(
            ctx, AIM_QUAD_RAD_BECKE, 0.85, 80.0, &bf0, nb, basin_centers,
            have_sym ? &sym_orb : NULL, 50, &n_r, &rad_r, &rad_w, &n_ang, &ang_d3, &ang_w);
    }
    if (rc == AIM_OK && (n_r > INT32_MAX / n_ang ||
        (size_t)nb > SIZE_MAX / (size_t)n_r / (size_t)n_ang / (3u * sizeof(double)))) {
        rc = AIM_ERR_RANGE;
    }
    if (rc == AIM_OK) {
        tot_pts = (aim_int)nb * (aim_int)n_r * (aim_int)n_ang;
        pts_xyz = malloc(3u * (size_t)tot_pts * sizeof(double));
        pts_w = malloc((size_t)tot_pts * sizeof(double));
        pts_rho0 = calloc((size_t)tot_pts, sizeof(double));
        pts_rho1 = calloc(3u * (size_t)tot_pts, sizeof(double));
        pts_owner = calloc((size_t)tot_pts, sizeof(int32_t));
        if (!pts_xyz || !pts_w || !pts_rho0 || !pts_rho1 || !pts_owner) {
            rc = AIM_ERR_NOMEM;
        }
    }

    const int32_t sym_orb_n_orbits = have_sym ? sym_orb.n_orbits : nb;
    if (rc == AIM_OK) {
        aim_rsp_elec_grid_job gj = {
            nb, basin_centers, n_r, n_ang, rad_r, rad_w, ang_d3, ang_w,
            &bf0, resp_wfn, nao, no, occ_val, C_mo, C1_occ,
            pts_xyz, pts_w, pts_rho0, pts_rho1, pts_owner,
            have_sym ? &sym_grp : NULL, have_sym ? &sym_orb : NULL, basin_perm, 0
        };
        aim_rsp_note(ctx, 3, "bulk cubature: %d basins x %d radial x %d angular = %lld points (%d site orbits), start", (int)nb, (int)n_r,
                     (int)n_ang, (long long)tot_pts, (int)sym_orb_n_orbits);
        aim_parallel_for(ctx, tot_pts, aim_rsp_elec_grid_worker, &gj);
        aim_rsp_note(ctx, 4, "bulk cubature: first pass done");
        const int64_t n_per_c = (int64_t)n_r * (int64_t)n_ang;
        const int64_t n_rep_pts = (int64_t)(have_sym ? sym_orb_n_orbits : nb) * n_per_c;
        gj.rotate = (have_sym && aim_ctx_param_i64_or(ctx, "obs.partner_rotation", 1) != 0) ? 1 : 0;
        if (have_sym) aim_parallel_for(ctx, tot_pts, aim_rsp_elec_partner_worker, &gj);
        if (gj.rotate) {
            /* verified at run time: the rotated values against the direct ones at sample points of every partner grid;
             * the response orbitals are as symmetric as the CPHF solution is converged */
            double worst = aim_rsp_elec_check_rotation(&gj, n_per_c);
            if (!(worst <= 1e-5)) {
                gj.rotate = 0;
                aim_parallel_for(ctx, tot_pts, aim_rsp_elec_partner_worker, &gj);
            }
        }
        aim_sym_work_add(ctx, AIM_SYM_WORK_RSP_PSI, (have_sym && gj.rotate) ? n_rep_pts : (int64_t)tot_pts);
        for (aim_int k = 0; k < tot_pts; ++k) {
            if (pts_owner[k] < 0 || !isfinite(pts_w[k])) {
                rc = pts_owner[k] < 0 ? pts_owner[k] : AIM_ERR_NOMEM;
                break;
            }
        }
    }
    free(basin_perm);
    aim_sym_orbits_free(&sym_orb);
    aim_sym_group_free(&sym_grp);

    double *N_b = calloc((size_t)nb, sizeof(double));
    double *dip_b = calloc(3u * (size_t)nb, sizeof(double));
    double *dN_bulk = calloc(3u * (size_t)nb, sizeof(double));
    double *dN_ias = calloc(3u * (size_t)nb, sizeof(double));
    double *a_bulk = calloc(9u * (size_t)nb, sizeof(double));
    double *a_ias = calloc(9u * (size_t)nb, sizeof(double));
    double *a_ct = calloc(9u * (size_t)nb, sizeof(double));
    double *dip_bf = calloc(3u * (size_t)nb, sizeof(double));
    double *G_mat = calloc((size_t)nb * (size_t)nb, sizeof(double));
    if (!N_b || !dip_b || !dN_bulk || !dN_ias || !a_bulk || !a_ias || !a_ct || !dip_bf || !G_mat) {
        rc = AIM_ERR_NOMEM;
    }

    if (rc == AIM_OK) {
        for (aim_int k = 0; k < tot_pts; ++k) {
            double w = pts_w[k];
            if (w == 0.0) continue;
            int32_t b = pts_owner[k];
            const double *pt = pts_xyz + 3u * (size_t)k;
            const double *rb = basin_centers + 3u * (size_t)b;
            double dr[3] = {pt[0] - rb[0], pt[1] - rb[1], pt[2] - rb[2]};
            double rho0 = pts_rho0[k];
            N_b[b] += w * rho0;
            for (int i = 0; i < 3; ++i) {
                dip_b[3u * (size_t)b + (size_t)i] -= w * dr[i] * rho0;
            }
            for (int dir = 0; dir < 3; ++dir) {
                double rho1 = pts_rho1[3u * (size_t)k + (size_t)dir];
                dN_bulk[3u * (size_t)b + (size_t)dir] += w * rho1;
                for (int i = 0; i < 3; ++i) {
                    a_bulk[9u * (size_t)b + 3u * (size_t)i + (size_t)dir] -= w * dr[i] * rho1;
                }
            }
        }
    }

    /* 5. Exact 2D IAS moving-boundary surface integrals & 2D IAS conductance G_AB */
    if (rc == AIM_OK && nb > 1) {
        int32_t max_pairs = nb * (nb - 1) / 2;
        aim_rsp_ias_pair_task *tasks = calloc((size_t)max_pairs, sizeof(*tasks));
        if (!tasks) rc = AIM_ERR_NOMEM;
        int32_t n_pairs = 0;
        double *scr = malloc((size_t)bf0.n_scratch * sizeof(double));
        if (!scr) rc = AIM_ERR_NOMEM;

        for (int32_t A = 0; rc == AIM_OK && A < nb; ++A) {
            for (int32_t B = A + 1; B < nb; ++B) {
                double vec[3] = {
                    basin_centers[3 * B + 0] - basin_centers[3 * A + 0],
                    basin_centers[3 * B + 1] - basin_centers[3 * A + 1],
                    basin_centers[3 * B + 2] - basin_centers[3 * A + 2]
                };
                double dAB = sqrt(vec[0] * vec[0] + vec[1] * vec[1] + vec[2] * vec[2]);
                if (!(dAB > 1e-6 && dAB < 9.0)) continue;
                aim_rsp_ias_pair_task task;
                memset(&task, 0, sizeof(task));
                task.A = A;
                task.B = B;
                task.dAB = dAB;
                for (int c = 0; c < 3; ++c) {
                    task.mid[c] = 0.5 * (basin_centers[3 * A + c] + basin_centers[3 * B + c]);
                }
                aim_rsp_ortho_pair_basis(vec, task.ex, task.ey, task.ez);
                /* Quick on-axis + inner-ring adjacency check */
                int adjacent = 0;
                double dummy_z = 0.0;
                int dummy_s = 1;
                if (aim_rsp_ias_cross_bisect(&bf0, task.mid, task.ez, A, B,
                                             -0.48 * dAB, 0.48 * dAB, &dummy_z, &dummy_s, scr)) {
                    adjacent = 1;
                }
                for (int r = 0; !adjacent && r < 4; ++r) {
                    double ang = (double)r * (AIM_TWO_PI * 0.25);
                    double ptest[3] = {
                        task.mid[0] + 0.30 * (cos(ang) * task.ex[0] + sin(ang) * task.ey[0]),
                        task.mid[1] + 0.30 * (cos(ang) * task.ex[1] + sin(ang) * task.ey[1]),
                        task.mid[2] + 0.30 * (cos(ang) * task.ex[2] + sin(ang) * task.ey[2])
                    };
                    if (aim_rsp_ias_cross_bisect(&bf0, ptest, task.ez, A, B,
                                                 -0.48 * dAB, 0.48 * dAB, &dummy_z, &dummy_s, scr)) {
                        adjacent = 1;
                    }
                }
                if (adjacent) tasks[n_pairs++] = task;
            }
        }
        free(scr);
        aim_rsp_note(ctx, 4, "IAS: %d adjacent pairs of %d", (int)n_pairs, (int)max_pairs);

        if (rc == AIM_OK && n_pairs > 0) {
            const double qtol = aim_quad_ctx_tol(ctx);
            const int32_t np_ias_max = (qtol >= 1e-3) ? 16 : ((aim_quad_ctx_max_lebedev(ctx) >= 590) ? 32 : 24);
            const double r_max_ias = 7.5;
            aim_rsp_ias_probe_ctx iprobe = {&bf0, n_pairs, tasks, r_max_ias};
            aim_quad_1d_opts ias_opts = {
                fmax(0.1 * qtol, 1e-8),
                fmax(qtol, 1e-6),
                aim_quad_ctx_max_radial_panels(ctx),
                10, 0, 0, NULL
            };
            int32_t nr_ias = 0;
            double *u_ias = NULL, *wu_ias = NULL;
            rc = aim_quad_build_rule_1d(ctx, 0.0, 1.0, 1, aim_rsp_ias_rad_probe_fn, &iprobe, &ias_opts,
                                        &nr_ias, &u_ias, &wu_ias, NULL);
            if (rc == AIM_OK && nr_ias > 0) {
                int32_t *ring_np = calloc((size_t)nr_ias, sizeof(int32_t));
                int32_t *ring_off = calloc((size_t)(nr_ias + 1), sizeof(int32_t));
                if (!ring_np || !ring_off) {
                    free(ring_np); free(ring_off);
                    rc = AIM_ERR_NOMEM;
                } else {
                    ring_off[0] = 0;
                    for (int32_t ir = 0; ir < nr_ias; ++ir) {
                        double u = u_ias[ir];
                        double r_perp = r_max_ias * (0.25 * u + 0.75 * u * u);
                        int32_t rnp = 2 * (int32_t)ceil(0.5 * (double)np_ias_max * (r_perp / 2.0));
                        if (rnp < 6) rnp = 6;
                        if (rnp > np_ias_max) rnp = np_ias_max;
                        ring_np[ir] = rnp;
                        ring_off[ir + 1] = ring_off[ir] + rnp;
                    }
                    const int32_t n_pts_pair = ring_off[nr_ias];
                    aim_int n_slots = (aim_int)n_pairs * (aim_int)n_pts_pair;
                    aim_rsp_ias_pt_slot *slots = calloc((size_t)n_slots, sizeof(*slots));
                    if (!slots) {
                        rc = AIM_ERR_NOMEM;
                    } else {
                        int32_t err_flag = 0;
                        aim_rsp_ias_slot_job sj = {
                            n_pairs, nr_ias, n_pts_pair, r_max_ias, u_ias, wu_ias, ring_np, ring_off,
                            &bf0, resp_wfn, nao, no, occ_val, C_mo, C1_occ, tasks, slots, &err_flag
                        };
                        aim_rsp_note(ctx, 5, "IAS: %lld surface points (%d pairs x %d), start", (long long)n_slots, (int)n_pairs, (int)n_pts_pair);
                        aim_parallel_for(ctx, n_slots, aim_rsp_ias_slot_worker, &sj);
                        aim_rsp_note(ctx, 6, "IAS: surface points done");
                        if (err_flag) rc = AIM_ERR_NOMEM;
                        for (int32_t p = 0; rc == AIM_OK && p < n_pairs; ++p) {
                            int32_t A = tasks[p].A, B = tasks[p].B;
                            const double *RA = basin_centers + 3u * (size_t)A;
                            const double *RB = basin_centers + 3u * (size_t)B;
                            double Gp = 0.0, dPhi[3] = {0.0}, x0_dPhi[9] = {0.0};
                            aim_int base_s = (aim_int)p * (aim_int)n_pts_pair;
                            for (int32_t s = 0; s < n_pts_pair; ++s) {
                                const aim_rsp_ias_pt_slot *sl = &slots[base_s + s];
                                Gp += sl->G;
                                for (int b = 0; b < 3; ++b) {
                                    dPhi[b] += sl->dPhi[b];
                                    for (int i = 0; i < 3; ++i) x0_dPhi[3 * i + b] += sl->x0_rho_dPhi[3 * i + b];
                                }
                            }
                            G_mat[(size_t)A * (size_t)nb + (size_t)B] = Gp;
                            G_mat[(size_t)B * (size_t)nb + (size_t)A] = Gp;
                            for (int b = 0; b < 3; ++b) {
                                dN_ias[3u * (size_t)A + (size_t)b] += dPhi[b];
                                dN_ias[3u * (size_t)B + (size_t)b] -= dPhi[b];
                                for (int i = 0; i < 3; ++i) {
                                    double xm = x0_dPhi[3 * i + b];
                                    a_ias[9u * (size_t)A + 3u * (size_t)i + (size_t)b] -= (xm - RA[i] * dPhi[b]);
                                    a_ias[9u * (size_t)B + 3u * (size_t)i + (size_t)b] += (xm - RB[i] * dPhi[b]);
                                }
                            }
                        }
                        free(slots);
                    }
                    free(ring_np); free(ring_off);
                }
            }
            free(u_ias); free(wu_ias);
        }
        free(tasks);
    }

    /* 6. Hodge / Kirchhoff Laplacian solves on 2D IAS conductance graph G_AB */
    if (rc == AIM_OK && nb > 1) {
        size_t nbb = (size_t)nb * (size_t)nb;
        double *L_mat = calloc(nbb, sizeof(double));
        double *L_eval = malloc((size_t)nb * sizeof(double));
        double *L_evec = malloc(nbb * sizeof(double));
        double *dq_rhs = malloc((size_t)nb * sizeof(double));
        double *phi_sol = malloc((size_t)nb * sizeof(double));
        if (!L_mat || !L_eval || !L_evec || !dq_rhs || !phi_sol) {
            rc = AIM_ERR_NOMEM;
        } else {
            double *G_work = malloc(nbb * sizeof(double));
            if (!G_work) {
                rc = AIM_ERR_NOMEM;
            } else {
                memcpy(G_work, G_mat, nbb * sizeof(double));
                for (int32_t a = 0; a < nb; ++a) {
                    double deg = 0.0;
                    for (int32_t b = 0; b < nb; ++b) {
                        if (a != b) deg += G_work[(size_t)a * (size_t)nb + (size_t)b];
                    }
                    if (!(deg > 1e-14)) {
                        for (int32_t b = 0; b < nb; ++b) {
                            if (a == b) continue;
                            double dx = basin_centers[3 * a + 0] - basin_centers[3 * b + 0];
                            double dy = basin_centers[3 * a + 1] - basin_centers[3 * b + 1];
                            double dz = basin_centers[3 * a + 2] - basin_centers[3 * b + 2];
                            double w = 1e-10 / fmax(sqrt(dx * dx + dy * dy + dz * dz), 1.0);
                            G_work[(size_t)a * (size_t)nb + (size_t)b] += w;
                            G_work[(size_t)b * (size_t)nb + (size_t)a] += w;
                        }
                    }
                }
                for (int32_t a = 0; a < nb; ++a) {
                    double deg = 0.0;
                    for (int32_t b = 0; b < nb; ++b) {
                        if (a == b) continue;
                        double w = G_work[(size_t)a * (size_t)nb + (size_t)b];
                        L_mat[(size_t)a * (size_t)nb + (size_t)b] = -w;
                        deg += w;
                    }
                    L_mat[(size_t)a * (size_t)nb + (size_t)a] = deg;
                }
                rc = aim_dsyev(nb, L_mat, L_eval, L_evec);
                double lmax = rc == AIM_OK ? L_eval[nb - 1] : 0.0;
                /* Helper loop for channel ch=-1 (static q) and ch=0,1,2 (dq/dE_ch) */
                for (int ch = -1; ch < 3 && rc == AIM_OK; ++ch) {
                    double mean_rhs = 0.0;
                    for (int32_t a = 0; a < nb; ++a) {
                        double val = (ch < 0)
                            ? (basin_Z[a] - N_b[a])
                            : -(dN_bulk[3 * a + ch] + dN_ias[3 * a + ch]);
                        dq_rhs[a] = val;
                        mean_rhs += val;
                    }
                    mean_rhs /= (double)nb;
                    for (int32_t a = 0; a < nb; ++a) dq_rhs[a] -= mean_rhs;
                    memset(phi_sol, 0, (size_t)(nb > 0 ? nb : 0) * sizeof(double));
                    for (int32_t k = 0; k < nb; ++k) {
                        if (!(L_eval[k] > 1e-13 * lmax)) continue;
                        double proj = 0.0;
                        for (int32_t a = 0; a < nb; ++a) proj += L_evec[(size_t)a * (size_t)nb + (size_t)k] * dq_rhs[a];
                        double fac = proj / L_eval[k];
                        for (int32_t a = 0; a < nb; ++a) phi_sol[a] += fac * L_evec[(size_t)a * (size_t)nb + (size_t)k];
                    }
                    for (int32_t a = 0; a < nb; ++a) {
                        for (int32_t b = 0; b < nb; ++b) {
                            if (a == b) continue;
                            double w = G_work[(size_t)a * (size_t)nb + (size_t)b];
                            if (!(w > 0.0)) continue;
                            double f_ab = w * (phi_sol[a] - phi_sol[b]);
                            for (int i = 0; i < 3; ++i) {
                                double rel = 0.5 * f_ab * (basin_centers[3 * a + i] - basin_centers[3 * b + i]);
                                if (ch < 0) dip_bf[3u * (size_t)a + (size_t)i] += rel;
                                else a_ct[9u * (size_t)a + 3u * (size_t)i + (size_t)ch] += rel;
                            }
                        }
                    }
                }
            }
            free(G_work);
        }
        free(L_mat); free(L_eval); free(L_evec); free(dq_rhs); free(phi_sol);
    }

    if (rc == AIM_OK) {
        double sum_tot[9] = {0.0}, sum_pol[9] = {0.0}, sum_ct[9] = {0.0}, sum_dq[3] = {0.0};
        for (int32_t a = 0; a < nb; ++a) {
            aim_electric_basin_result row;
            memset(&row, 0, sizeof(row));
            row.basin_index = a;
            row.atom_index = basin_atom[a];
            row.nuclear_charge = basin_Z[a];
            memcpy(row.center, basin_centers + 3u * (size_t)a, sizeof(row.center));
            row.N = N_b[a];
            row.q = basin_Z[a] - N_b[a];
            for (int i = 0; i < 3; ++i) {
                row.dipole_pol[i] = dip_b[3u * (size_t)a + (size_t)i];
                row.dipole_bond_flux[i] = dip_bf[3u * (size_t)a + (size_t)i];
                row.dN_bulk_dE[i] = dN_bulk[3u * (size_t)a + (size_t)i];
                row.dN_ias_dE[i] = dN_ias[3u * (size_t)a + (size_t)i];
                row.dq_dE[i] = -(row.dN_bulk_dE[i] + row.dN_ias_dE[i]);
                sum_dq[i] += row.dq_dE[i];
            }
            for (int k = 0; k < 9; ++k) {
                row.alpha_bulk[k] = a_bulk[9u * (size_t)a + (size_t)k];
                row.alpha_ias_surface[k] = a_ias[9u * (size_t)a + (size_t)k];
                row.alpha_pol[k] = row.alpha_bulk[k] + row.alpha_ias_surface[k];
                row.alpha_ct_flux[k] = a_ct[9u * (size_t)a + (size_t)k];
                row.alpha_total[k] = row.alpha_pol[k] + row.alpha_ct_flux[k];
                sum_pol[k] += row.alpha_pol[k];
                sum_ct[k] += row.alpha_ct_flux[k];
                sum_tot[k] += row.alpha_total[k];
            }
            row.alpha_iso = (row.alpha_total[0] + row.alpha_total[4] + row.alpha_total[8]) / 3.0;
            if (basins_out) basins_out[a] = row;
        }
        if (ias_conductance_out) {
            memcpy(ias_conductance_out, G_mat, (size_t)nb * (size_t)nb * sizeof(double));
        }
        if (rep_out) {
            memset(rep_out, 0, sizeof(*rep_out));
            double z_sum = 0.0;
            for (int32_t c = 0; c < nat; ++c) z_sum += resp_wfn->atomic_Z[c];
            rep_out->null_mode_occupied = -1;
            rep_out->null_mode_virtual = -1;
            rep_out->n_atoms = nat;
            rep_out->n_basins = nb;
            rep_out->n_non_nuclear = n_nna;
            rep_out->net_charge = z_sum - resp_wfn->nelec;
            memcpy(rep_out->mu_mol_exact, mu_mol, sizeof(mu_mol));
            memcpy(rep_out->alpha_mol_exact, alpha_mol, sizeof(alpha_mol));
            rep_out->alpha_iso_mol_exact = (alpha_mol[0] + alpha_mol[4] + alpha_mol[8]) / 3.0;
            double axx = alpha_mol[0], ayy = alpha_mol[4], azz = alpha_mol[8];
            double axy = 0.5 * (alpha_mol[1] + alpha_mol[3]);
            double axz = 0.5 * (alpha_mol[2] + alpha_mol[6]);
            double ayz = 0.5 * (alpha_mol[5] + alpha_mol[7]);
            double an2 = 0.5 * ((axx - ayy) * (axx - ayy) + (ayy - azz) * (ayy - azz) +
                                (azz - axx) * (azz - axx) + 6.0 * (axy * axy + axz * axz + ayz * ayz));
            rep_out->alpha_aniso_mol_exact = sqrt(fmax(0.0, an2));
            memcpy(rep_out->alpha_basin_sum, sum_tot, sizeof(sum_tot));
            memcpy(rep_out->alpha_pol_sum, sum_pol, sizeof(sum_pol));
            memcpy(rep_out->alpha_ct_flux_sum, sum_ct, sizeof(sum_ct));
            double err_a = 0.0, err_dq = 0.0;
            for (int k = 0; k < 9; ++k) err_a += fabs(sum_tot[k] - alpha_mol[k]);
            for (int i = 0; i < 3; ++i) err_dq += fabs(sum_dq[i]);
            rep_out->closure_error_alpha = err_a;
            rep_out->closure_error_charge_deriv = err_dq;
            rep_out->smallest_rotation_curvature_ha = min_curv;
            rep_out->n_negative_rotation_curvatures = n_neg;
        }
    }

    free(N_b); free(dip_b); free(dN_bulk); free(dN_ias); free(a_bulk); free(a_ias); free(a_ct);
    free(dip_bf); free(G_mat);
    free(rad_r); free(rad_w); free(ang_d3); free(ang_w);
    free(pts_xyz); free(pts_w); free(pts_rho0); free(pts_rho1); free(pts_owner);
    free(group); free(lead);
    free(attr_xyz); free(basin_centers); free(attr_cap); free(attr_weight);
    free(basin_atom); free(basin_Z);
    free(C_mo); free(C1_occ); free(D1);
    aim_wfn_destroy(owned_response);
    return rc;
}
