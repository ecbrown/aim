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
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"
#include "aim/observables.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#define AIM_RSP_PPM 1e6

typedef struct aim_rsp_grid {
    int32_t  n_atoms;
    aim_int  n_pts;
    double  *pts_xyz;
    double  *pts_w;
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

typedef struct aim_rsp_grid_job {
    int32_t          nat;
    const double    *at_xyz;
    int32_t          n_rad;
    int32_t          n_ang;
    const double    *rad_x;
    const double    *rad_w;
    const double    *ang_dir3;
    const double    *ang_w;
    aim_basin_field *bf;
    double          *pts_xyz;
    double          *pts_w;
    int32_t         *pts_owner;
} aim_rsp_grid_job;

static void aim_rsp_grid_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    aim_rsp_grid_job *jb = (aim_rsp_grid_job *)arg;
    double *scr = (double *)malloc((size_t)jb->bf->n_scratch * sizeof(double));
    const int32_t n_per_atom = jb->n_rad * jb->n_ang;
    const double Rm = 0.85;
    for (aim_int k = begin; k < end; ++k) {
        int32_t a = (int32_t)(k / n_per_atom);
        int32_t rem = (int32_t)(k % n_per_atom);
        int32_t ir = rem / jb->n_ang;
        int32_t ia = rem % jb->n_ang;
        double x = jb->rad_x[ir];
        double r_val = Rm * (1.0 + x) / fmax(1.0 - x, 1e-12);
        double dr_dx = 2.0 * Rm / fmax((1.0 - x) * (1.0 - x), 1e-24);
        double w_r = jb->rad_w[ir] * dr_dx * r_val * r_val;
        const double *d3 = jb->ang_dir3 + 3u * (size_t)ia;
        double pt[3] = {
            jb->at_xyz[3 * a + 0] + r_val * d3[0],
            jb->at_xyz[3 * a + 1] + r_val * d3[1],
            jb->at_xyz[3 * a + 2] + r_val * d3[2]
        };
        double w_bk = aim_rsp_becke_weight(jb->nat, jb->at_xyz, a, pt);
        jb->pts_xyz[3 * k + 0] = pt[0];
        jb->pts_xyz[3 * k + 1] = pt[1];
        jb->pts_xyz[3 * k + 2] = pt[2];
        jb->pts_w[k] = w_r * jb->ang_w[ia] * w_bk;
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
    aim_ctx *ctx, const aim_wfn *w0, const aim_wfn *w1,
    int32_t radial_n, int32_t lebedev_n, aim_rsp_grid *out)
{
    memset(out, 0, sizeof(*out));
    int32_t nat = w0->n_atoms;
    if (nat <= 0 || !w0->atom_xyz) return AIM_ERR_ARG;

    int32_t n_rad = (radial_n > 0) ? radial_n : 20;
    int32_t n_mu = 5;
    if (lebedev_n > 0) {
        n_mu = (int32_t)lround(sqrt((double)lebedev_n * 0.5));
        if (n_mu < 3) n_mu = 3;
        if (n_mu > 32767) return AIM_ERR_RANGE;
    }
    int32_t n_phi = 2 * n_mu;
    int32_t n_ang = n_mu * n_phi;
    if (n_rad > INT32_MAX / n_ang ||
        (size_t)nat > SIZE_MAX / (size_t)n_rad / (size_t)n_ang / (3u * sizeof(double))) {
        return AIM_ERR_RANGE;
    }
    aim_int tot_pts = (aim_int)nat * (aim_int)n_rad * (aim_int)n_ang;

    double *rad_x = (double *)malloc((size_t)n_rad * sizeof(double));
    double *rad_w = (double *)malloc((size_t)n_rad * sizeof(double));
    double *mu_x = (double *)malloc((size_t)n_mu * sizeof(double));
    double *mu_w = (double *)malloc((size_t)n_mu * sizeof(double));
    double *ang_d3 = (double *)malloc(3u * (size_t)n_ang * sizeof(double));
    double *ang_w = (double *)malloc((size_t)n_ang * sizeof(double));
    double *att_cap = (double *)malloc(4u*(size_t)nat*sizeof(double));
    double *pts_xyz = (double *)malloc(3u * (size_t)tot_pts * sizeof(double));
    double *pts_w = (double *)malloc((size_t)tot_pts * sizeof(double));
    int32_t *pts_owner = (int32_t *)malloc((size_t)tot_pts * sizeof(int32_t));
    if (!rad_x || !rad_w || !mu_x || !mu_w || !ang_d3 || !ang_w || !att_cap ||
        !pts_xyz || !pts_w || !pts_owner) {
        free(rad_x); free(rad_w); free(mu_x); free(mu_w); free(ang_d3); free(ang_w);
        free(att_cap); free(pts_xyz); free(pts_w); free(pts_owner);
        return AIM_ERR_NOMEM;
    }

    aim_gauss_legendre(n_rad, rad_x, rad_w);
    aim_gauss_legendre(n_mu, mu_x, mu_w);
    for (int32_t im = 0; im < n_mu; ++im) {
        double cz = mu_x[im];
        double sz = sqrt(fmax(0.0, 1.0 - cz * cz));
        double wth = mu_w[im] * (AIM_PI / (double)n_mu);
        for (int32_t ip = 0; ip < n_phi; ++ip) {
            double phi = (AIM_TWO_PI * (double)ip) / (double)n_phi;
            int32_t ia = im * n_phi + ip;
            ang_d3[3u * (size_t)ia + 0] = sz * cos(phi);
            ang_d3[3u * (size_t)ia + 1] = sz * sin(phi);
            ang_d3[3u * (size_t)ia + 2] = cz;
            ang_w[ia] = wth;
        }
    }
    double *attractors = att_cap + nat;
    int32_t status = aim_rsp_find_attractors(w0, w1, attractors, att_cap);
    if (status != AIM_OK) {
        free(rad_x); free(rad_w); free(mu_x); free(mu_w);
        free(ang_d3); free(ang_w); free(att_cap); free(pts_xyz); free(pts_w); free(pts_owner);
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
    aim_rsp_grid_job jb;
    jb.nat = nat; jb.at_xyz = w0->atom_xyz;
    jb.n_rad = n_rad; jb.n_ang = n_ang;
    jb.rad_x = rad_x; jb.rad_w = rad_w;
    jb.ang_dir3 = ang_d3; jb.ang_w = ang_w;
    jb.bf = &bf;
    jb.pts_xyz = pts_xyz; jb.pts_w = pts_w; jb.pts_owner = pts_owner;
    int32_t capture = aim_basin_fit_capture(&bf, att_cap);
    status = capture > 0 ? AIM_ERR_CONVERGE : capture;
    if (status == AIM_OK) aim_parallel_for(ctx, tot_pts, aim_rsp_grid_worker, &jb);

    free(rad_x); free(rad_w); free(mu_x); free(mu_w);
    free(ang_d3); free(ang_w); free(att_cap);

    if (status != AIM_OK) {
        free(pts_xyz); free(pts_w); free(pts_owner);
        return status;
    }
    for (aim_int k = 0; k < tot_pts; ++k) {
        if (pts_owner[k] < 0 || !isfinite(pts_w[k])) {
            status = pts_owner[k] < 0 ? pts_owner[k] : AIM_ERR_NOMEM;
            free(pts_xyz); free(pts_w); free(pts_owner);
            return status;
        }
    }
    out->n_atoms = nat;
    out->n_pts = tot_pts;
    out->pts_xyz = pts_xyz;
    out->pts_w = pts_w;
    out->pts_owner = pts_owner;
    return AIM_OK;
}

static void aim_rsp_free_grid(aim_rsp_grid *g)
{
    if (!g) return;
    free(g->pts_xyz);
    free(g->pts_w);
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
    int32_t radial_n,
    int32_t lebedev_n,
    aim_state_interaction_atom *atoms_out,
    aim_state_interaction_report *rep_out)
{
    if (!wfn_0 || wfn_0->n_atoms <= 0 || wfn_0->nao <= 0) return AIM_ERR_ARG;
    if (!isfinite(delta_E_au) || (tdm_ao_opt && delta_E_au <= 0.0)) return AIM_ERR_ARG;
    const aim_wfn *w1 = wfn_1 ? wfn_1 : wfn_0;
    if (w1->nao != wfn_0->nao || w1->n_atoms != wfn_0->n_atoms) return AIM_ERR_ARG;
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

    if (radial_n <= 0 || aim_ctx_param_is_set_key(ctx, "obs.transition_radial")) {
        radial_n = (int32_t)aim_ctx_param_i64_or(ctx, "obs.transition_radial", 14);
    }
    if (lebedev_n <= 0 || aim_ctx_param_is_set_key(ctx, "obs.transition_lebedev")) {
        lebedev_n = (int32_t)aim_ctx_param_i64_or(ctx, "obs.transition_lebedev", 38);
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
        m_ex[c] = angular / (2.0 * AIM_C_AU);
    }
    if (rc != AIM_OK) {
        free(S); free(gamma01); free(dip); free(lin); free(ang);
        return rc;
    }

    aim_rsp_grid grid;
    rc = aim_rsp_build_grid(ctx, wfn_0, w1, radial_n, lebedev_n, &grid);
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

        double scale_m = w / (2.0 * AIM_C_AU);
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
            (ra[1] * j_acc[3 * a + 2] - ra[2] * j_acc[3 * a + 1]) / (2.0 * AIM_C_AU),
            (ra[2] * j_acc[3 * a + 0] - ra[0] * j_acc[3 * a + 2]) / (2.0 * AIM_C_AU),
            (ra[0] * j_acc[3 * a + 1] - ra[1] * j_acc[3 * a + 0]) / (2.0 * AIM_C_AU)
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
        !w->xc_lambdas || !w->xc_ao_mats || !w->xc_det_mode_a || !w->xc_det_mode_b ||
        w->n_xc_r1_vecs != 0 || w->xc_r1_vecs)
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
            g[((size_t)b * 3 + j) * n + mu] = -(r[k] - origin[k]) / (2 * AIM_C_AU);
            g[((size_t)b * 3 + k) * n + mu] = (r[j] - origin[j]) / (2 * AIM_C_AU);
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
                f1[p] = -ang[(size_t)b * mm + (size_t)mu * m + nu] / (2 * AIM_C_AU);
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
                if (!(fabs(eval[k]) > 1e-12 * scale)) {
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
            v /= (2 * AIM_C_AU);
            double r2_expect = q_expect[0] + q_expect[3] + q_expect[5];
            double dia = -((a == b ? r2_expect : 0.0) - q_expect[qi[a][b]]) /
                         (4 * AIM_C_AU * AIM_C_AU);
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

static int32_t aim_rsp_recontract_wfx_response_basis(
    const aim_wfn *source, aim_wfn **owned_out, const aim_wfn **basis_out)
{
    if (!source || !owned_out || !basis_out) return AIM_ERR_ARG;
    *owned_out = NULL;
    *basis_out = source;
    if (!aim_rsp_raw_primitive_basis(source)) return AIM_OK;
    if (source->wfx_basis_archive_missing) return AIM_ERR_UNSUPPORTED;
    if (source->n_basis_shells <= 0 || source->n_basis_shell_primitives <= 0)
        return AIM_OK; /* An in-memory raw-primitive handle already defines its literal basis. */
    int source_single = fabs(source->nelec - 1.0) < 1e-6;
    if (source->wfx_is_spinor || source->n_edf || source->mo_C_im || source->no_exchange ||
        (source->n_xc_modes &&
         !((source_single && aim_rsp_exact_one_electron_cumulant(source)) ||
           (!source_single && aim_rsp_exact_rhf_determinant_exchange(source)))) ||
        source->n_freq1 || source->n_freq2 || source->nuclear_vel ||
        source->em_n_pulse_modes || source->em_has_vec_potential ||
        source->em_london_giao || source->em_has_gauge_origin || source->has_ext_field_frame ||
        source->ext_efield[0] != 0.0 || source->ext_efield[1] != 0.0 || source->ext_efield[2] != 0.0 ||
        source->ext_bfield[0] != 0.0 || source->ext_bfield[1] != 0.0 || source->ext_bfield[2] != 0.0)
        return AIM_ERR_UNSUPPORTED;
    if (!aim_rsp_spin_labels_supported(source, source_single)) return AIM_ERR_UNSUPPORTED;

    aim_wfn_basis_shells shells;
    if (aim_wfn_get_basis_shells(source, &shells) != AIM_OK ||
        shells.n_shells <= 0 || shells.n_primitives <= 0 || !shells.center_index ||
        !shells.angular_momentum || !shells.is_cartesian || !shells.coefficients_are_normalized ||
        !shells.primitive_offsets || !shells.exponents || !shells.contraction_coefficients)
        return AIM_ERR_UNSUPPORTED;
    const int32_t cart = shells.is_cartesian[0];
    const int32_t normalized = shells.coefficients_are_normalized[0];
    int64_t nao64 = 0;
    for (int32_t i = 0; i < shells.n_shells; ++i) {
        if (shells.is_cartesian[i] != cart || shells.coefficients_are_normalized[i] != normalized ||
            shells.angular_momentum[i] < 0 || shells.angular_momentum[i] > AIM_MAX_ANGULAR_MOMENTUM ||
            shells.primitive_offsets[i] < 0 || shells.primitive_offsets[i + 1] <= shells.primitive_offsets[i])
            return AIM_ERR_UNSUPPORTED;
        int32_t l = shells.angular_momentum[i];
        nao64 += cart ? ((int64_t)(l + 1) * (l + 2)) / 2 : (2 * (int64_t)l + 1);
        if (nao64 > AIM_MAX_SQUARE) return AIM_ERR_RANGE;
    }
    int32_t nao = (int32_t)nao64, nraw = source->nao, nmo = source->n_no;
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
    if (fabs(recontracted->nelec - source->nelec) > 1e-10 * fmax(1.0, source->nelec)) {
        status = AIM_ERR_UNSUPPORTED;
        goto done;
    }
    recontracted->pair_unavailable = source->pair_unavailable;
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

int32_t aim_eval_magnetic_response(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t radial_n,
    int32_t lebedev_n,
    aim_magnetic_atom_result *atoms_out,
    double *nmr_basin_matrix_ppm_out,
    aim_magnetic_response_report *rep_out)
{
    if (!wfn || wfn->n_atoms <= 0 || wfn->nao <= 0) return AIM_ERR_ARG;
    aim_wfn *owned_response = NULL;
    const aim_wfn *response_wfn = wfn;
    int32_t rc = aim_rsp_recontract_wfx_response_basis(wfn, &owned_response, &response_wfn);
    if (rc != AIM_OK) return rc;
    int32_t nat = response_wfn->n_atoms, n = response_wfn->nao;
    if (n > (INT32_MAX-1)/4 || (size_t)n > SIZE_MAX/48u/(size_t)n/sizeof(double) ||
        (size_t)nat > SIZE_MAX/(size_t)nat/sizeof(double)) {
        aim_wfn_destroy(owned_response);
        return AIM_ERR_RANGE;
    }
    aim_wfn ext;
    memset(&ext, 0, sizeof(ext));
    rc = aim_rsp_london_basis(response_wfn, &ext);
    if (rc != AIM_OK) {
        free(ext.terms); free(ext.ao_term_off); aim_wfn_destroy(owned_response);
        return rc;
    }
    if (radial_n <= 0 || aim_ctx_param_is_set_key(ctx, "obs.magnetic_radial")) {
        radial_n = (int32_t)aim_ctx_param_i64_or(ctx, "obs.magnetic_radial", 14);
    }
    if (lebedev_n <= 0 || aim_ctx_param_is_set_key(ctx, "obs.magnetic_lebedev")) {
        lebedev_n = (int32_t)aim_ctx_param_i64_or(ctx, "obs.magnetic_lebedev", 38);
    }
    int32_t m = ext.nao;
    size_t mm = (size_t)m*m;
    double *D1 = calloc(3u*mm, sizeof(double));
    double chi_mol[9] = {0.0}, coc[3], min_curvature = NAN;
    int32_t n_negative = 0;
    aim_rsp_center_of_charge(response_wfn, coc);
    rc = D1 ? aim_rsp_london_cphf(ctx, response_wfn, &ext, coc, D1, chi_mol, &min_curvature, &n_negative) : AIM_ERR_NOMEM;
    if (rc != AIM_OK) {
        free(ext.terms); free(ext.ao_term_off); free(D1); aim_wfn_destroy(owned_response);
        return rc;
    }

    aim_rsp_grid grid;
    rc = aim_rsp_build_grid(ctx, response_wfn, response_wfn, radial_n, lebedev_n, &grid);
    if (rc != AIM_OK) {
        free(ext.terms); free(ext.ao_term_off); free(D1); aim_wfn_destroy(owned_response);
        return rc;
    }

    double *ao_j = calloc(4u*(size_t)m, sizeof(double));
    double *chi_loc = (double *)calloc((size_t)nat * 9u, sizeof(double));
    double *F_flux = (double *)calloc((size_t)nat * 9u, sizeof(double));
    double *sig_mat = (double *)calloc((size_t)nat * (size_t)nat, sizeof(double));
    if (!ao_j || !chi_loc || !F_flux || !sig_mat) {
        free(ao_j); free(chi_loc); free(F_flux); free(sig_mat);
        aim_rsp_free_grid(&grid);
        free(ext.terms); free(ext.ao_term_off); free(D1);
        aim_wfn_destroy(owned_response);
        return AIM_ERR_NOMEM;
    }

    for (aim_int k = 0; k < grid.n_pts; ++k) {
        double weight = grid.pts_w[k];
        if (weight == 0.0) continue;
        const double *pt = grid.pts_xyz + 3*k;
        int32_t a = grid.pts_owner[k];
        rc = aim_eval_ao_jet(&ext, pt, 1, ao_j);
        if (rc != AIM_OK) goto finish_response;

        /* Electric current response in the augmented real AO representation.
         * D1 already includes both London phases and coupled orbital rotations. */
        double J[9] = {0.0}, rho = 0.0;
        for (int mu=0; mu<m; ++mu) {
            if (ao_j[mu] == 0.0) continue;
            int nket = mu<n ? m : n;
            for (int nu=0; nu<nket; ++nu) {
                if (mu<n && nu<n) rho += ao_j[mu]*ao_j[nu]*response_wfn->dm1_ao[(size_t)mu*n+nu];
                for (int b=0; b<3; ++b) {
                    double v=weight*ao_j[mu]*D1[(size_t)b*mm+(size_t)mu*m+nu];
                    for (int d=0; d<3; ++d) J[3*d+b]+=v*ao_j[(size_t)(d+1)*m+nu];
                }
            }
        }
        for (int b=0; b<3; ++b) {
            int j=(b+1)%3, l=(b+2)%3;
            double coeff=weight*rho/(2*AIM_C_AU);
            J[3*j+b]+=coeff*(pt[l]-coc[l]);
            J[3*l+b]-=coeff*(pt[j]-coc[j]);
        }
        double dra[3] = {
            pt[0] - response_wfn->atom_xyz[3*a],
            pt[1] - response_wfn->atom_xyz[3*a+1],
            pt[2] - response_wfn->atom_xyz[3*a+2]
        };
        double inv_2c = 1.0 / (2.0 * AIM_C_AU);
        for (int b = 0; b < 3; ++b) {
            F_flux[(size_t)a * 9u + 0u * 3u + (size_t)b] += J[0 * 3 + b];
            F_flux[(size_t)a * 9u + 1u * 3u + (size_t)b] += J[1 * 3 + b];
            F_flux[(size_t)a * 9u + 2u * 3u + (size_t)b] += J[2 * 3 + b];

            chi_loc[(size_t)a * 9u + 0u * 3u + (size_t)b] += inv_2c * (dra[1] * J[2 * 3 + b] - dra[2] * J[1 * 3 + b]);
            chi_loc[(size_t)a * 9u + 1u * 3u + (size_t)b] += inv_2c * (dra[2] * J[0 * 3 + b] - dra[0] * J[2 * 3 + b]);
            chi_loc[(size_t)a * 9u + 2u * 3u + (size_t)b] += inv_2c * (dra[0] * J[1 * 3 + b] - dra[1] * J[0 * 3 + b]);

        }

        /* Biot-Savart NMR isotropic shielding at every target nucleus N from basin A */
        for (int32_t nuc = 0; nuc < nat; ++nuc) {
            double drn[3] = {
                pt[0] - response_wfn->atom_xyz[3 * nuc + 0],
                pt[1] - response_wfn->atom_xyz[3 * nuc + 1],
                pt[2] - response_wfn->atom_xyz[3 * nuc + 2]
            };
            double r2 = drn[0] * drn[0] + drn[1] * drn[1] + drn[2] * drn[2];
            double r = sqrt(r2);
            if (r == 0.0) continue;
            double r3 = r2 * r;
            double trace_bs =
                (drn[1] * J[2 * 3 + 0] - drn[2] * J[1 * 3 + 0]) +
                (drn[2] * J[0 * 3 + 1] - drn[0] * J[2 * 3 + 1]) +
                (drn[0] * J[1 * 3 + 2] - drn[1] * J[0 * 3 + 2]);
            /* Convert induced B_ind(N)/B_0 to ppm shielding tensor trace/3 (sign: opposing B_0 is +) */
            sig_mat[(size_t)nuc * (size_t)nat + (size_t)a] -=
                (AIM_RSP_PPM / (3.0 * AIM_C_AU * r3)) * trace_bs;
        }
    }

    double sum_chi_loc[9] = {0.0};
    double sum_chi_flx[9] = {0.0};
    double inv_2c = 1.0 / (2.0 * AIM_C_AU);
    for (int32_t a = 0; a < nat; ++a) {
        double ra[3] = {
            response_wfn->atom_xyz[3 * a + 0] - coc[0],
            response_wfn->atom_xyz[3 * a + 1] - coc[1],
            response_wfn->atom_xyz[3 * a + 2] - coc[2]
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
    aim_rsp_free_grid(&grid);
    free(ext.terms); free(ext.ao_term_off); free(D1);
    aim_wfn_destroy(owned_response);
    return rc;
}
