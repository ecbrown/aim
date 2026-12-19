/*
 * aim_zero_ode.c -- Zero-ODE Variational IAS and Gauss-Maxwell Surface Flux Solver,
 *                     and the compatibility basin entry point (CONVENTIONS.md Section 6.5)
 *
 *   1) aim_ias_gauss_maxwell_zero_ode:
 *      Determines the 2D zero-flux interatomic surface patch S_{cup|other} cap B_{R_ball}
 *      via 100% analytical-Hessian damped Gauss-Newton Chebyshev-Fourier collocation
 *      (the 0-iteration circular mirror-disk short-circuit on symmetric diatomics is off in 1.7.1),
 *      closes partial(Omega_cup cap B_{R_ball}) with the analytical spherical cap on S_{R_ball}
 *      to cancel all 1/r^{l+2} multipole tails identically, and computes Q(Omega_cup) and
 *      N(Omega_cup) purely from 2D Boys-Hermite electric-field surface flux (zero ODE path
 *      tracing, zero finite differences, zero 3D volume grid points).  One surface only: the
 *      result is a ball-bounded region, not in general a whole atomic basin.
 *   2) aim_integrate_basins_zero_ode:
 *      Despite its name, NOT trajectory-free: the ray integrator's atomic properties, with
 *      V_BIE from a multi-center Becke grid assigned by steepest ascent.
 *
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"

static inline void aim_v3_cross(const double a[3], const double b[3], double out[3])
{
    out[0] = a[1] * b[2] - a[2] * b[1];
    out[1] = a[2] * b[0] - a[0] * b[2];
    out[2] = a[0] * b[1] - a[1] * b[0];
}

static inline double aim_v3_dot(const double a[3], const double b[3])
{
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

typedef struct aim_topology_ode_ctx {
    const aim_density_source *src;
    double *scratch;
} aim_topology_ode_ctx;

static int32_t aim_topology_jet_cb(
    void *user, const double xyz[3], int32_t order,
    double *val_out, double grad_out[3], double hess_out[9])
{
    const aim_topology_ode_ctx *tc = (const aim_topology_ode_ctx *)user;
    double rho = NAN;
    const int32_t rc = tc->src->eval(tc->src->user, xyz, order, tc->scratch, &rho, grad_out, hess_out);
    if (rc != AIM_OK) return rc < 0 ? rc : AIM_ERR_ARG;
    *val_out = rho;
    return (isfinite(rho) && rho > 0.0) ? AIM_OK : AIM_ERR_CONVERGE;
}

int32_t aim_topology_flow_advance(
    const aim_density_source *src, double *scratch, const double xyz[3], int32_t direction_sign,
    double max_step, double *step_size_io, int32_t *explicit_rejections_io,
    double xyz_next[3], double *accepted_step_out)
{
    if (!src || !src->eval || !scratch || !xyz || !xyz_next || !step_size_io ||
        direction_sign == 0 || !(max_step > 0.0) || !isfinite(max_step) ||
        !isfinite(*step_size_io)) return AIM_ERR_ARG;
    aim_topology_ode_ctx tctx = {src, scratch};
    const aim_ode3_problem prob = {aim_topology_jet_cb, NULL, &tctx, direction_sign, 1e-14};
    double cur[3] = {xyz[0], xyz[1], xyz[2]};
    double u[3] = {0.0, 0.0, 0.0}, val = 0.0, g[3] = {0.0, 0.0, 0.0}, gn = 0.0;
    const int32_t rc0 = aim_ode3_eval_unit(&prob, cur, u, &val, g, &gn, NULL);
    if (rc0 != AIM_OK) return rc0;
    const aim_ode3_ctrl ctrl = {
        1.0,
        1e-6,
        0.0,
        fmax(1e-12, max_step * 1e-9),
        max_step,
        -1.0,
        0.0,
        3.0,
        4,
        1,
        0,
        0,
        0
    };
    const int32_t rc = aim_ode3_advance(
        &prob, &ctrl, cur, cur, &val, g, &gn, u, step_size_io,
        explicit_rejections_io, NULL, NULL, NULL, accepted_step_out, NULL);
    if (rc == AIM_OK) memcpy(xyz_next, cur, sizeof(cur));
    return rc;
}

/* Evaluate Chebyshev T_0..T_{nt-1}(x) and dT_n/dtau = 2 * dT_n/dx for x = 2*tau - 1 */
static void aim_cheb_tau(int32_t nt, double tau, double *T_out, double *dT_dtau_out)
{
    double x = 2.0 * tau - 1.0;
    T_out[0] = 1.0;
    dT_dtau_out[0] = 0.0;
    if (nt <= 1) return;
    T_out[1] = x;
    dT_dtau_out[1] = 2.0;
    double dTdx_prev2 = 0.0;
    double dTdx_prev1 = 1.0;
    for (int32_t n = 2; n < nt; ++n) {
        T_out[n] = 2.0 * x * T_out[n - 1] - T_out[n - 2];
        double dTdx = 2.0 * T_out[n - 1] + 2.0 * x * dTdx_prev1 - dTdx_prev2;
        dT_dtau_out[n] = 2.0 * dTdx;
        dTdx_prev2 = dTdx_prev1;
        dTdx_prev1 = dTdx;
    }
}

typedef struct aim_ias_mode {
    int32_t n;
    int32_t m;
    int32_t kind; /* 0 = zonal, 1 = cos(m*phi), 2 = sin(m*phi) */
} aim_ias_mode;

typedef struct aim_ias_col_ws {
    int32_t         n_col;
    int32_t         n_par;
    double          R_c[3];
    double          ez[3];
    double         *r_c;     /* [n_col] */
    double         *rp_c;    /* [n_col] */
    double         *erho_c;  /* [3 * n_col] */
    double         *ephi_c;  /* [3 * n_col] */
    double         *B_th;    /* [n_col * n_par] */
    double         *B_tht;   /* [n_col * n_par] */
    double         *B_thp;   /* [n_col * n_par] */
    double         *reg_w;   /* [n_par] */
    double         *ring_w;  /* [n_col] */
    double         *P_buf;   /* [3 * n_col] */
    double         *rho_buf; /* [n_col] */
    double         *grd_buf; /* [3 * n_col] */
    double         *hes_buf; /* [9 * n_col] */
    int32_t         status;  /* the status of the density evaluator where it failed (AIM_ERR_NOMEM), else AIM_OK */
} aim_ias_col_ws;

static int32_t aim_ias_eval_source_batch(
    aim_ctx *ctx,
    const aim_density_source *src,
    const aim_wfn *wfn_opt,
    aim_int n_pts,
    const double *pts,
    int32_t deriv_order,
    double *rho_out,
    double *grad_out,
    double *hess_out);

typedef struct aim_ias_eval_job {
    const aim_density_source *src;
    const double               *pts;
    int32_t                     deriv_order;
    double                     *rho_out;
    double                     *grad_out;
    double                     *hess_out;
    void                     *(*alloc_fn)(size_t);
    int32_t                    *pt_status;
} aim_ias_eval_job;

static void aim_ias_eval_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    const aim_ias_eval_job *jb = (const aim_ias_eval_job *)arg;
    size_t n_scr = (jb->src->n_scratch > 0) ? (size_t)jb->src->n_scratch : 1u;
    double *scratch = jb->alloc_fn ? (double *)jb->alloc_fn(n_scr * sizeof(double))
                                   : (double *)malloc(n_scr * sizeof(double));
    if (!scratch) {
        for (aim_int i = begin; i < end; ++i) jb->pt_status[i] = AIM_ERR_NOMEM;
        return;
    }
    for (aim_int i = begin; i < end; ++i) {
        double r = 0.0, g[3] = {0.0, 0.0, 0.0}, h[9] = {0.0};
        int32_t rc = jb->src->eval(
            jb->src->user, jb->pts + 3 * i, jb->deriv_order, scratch,
            jb->rho_out ? &jb->rho_out[i] : &r,
            (jb->grad_out && jb->deriv_order >= 1) ? &jb->grad_out[3 * i] : (jb->deriv_order >= 1 ? g : NULL),
            (jb->hess_out && jb->deriv_order >= 2) ? &jb->hess_out[9 * i] : (jb->deriv_order >= 2 ? h : NULL));
        jb->pt_status[i] = rc;
    }
    free(scratch);
}

static int32_t aim_ias_eval_source_batch(
    aim_ctx *ctx,
    const aim_density_source *src,
    const aim_wfn *wfn_opt,
    aim_int n_pts,
    const double *pts,
    int32_t deriv_order,
    double *rho_out,
    double *grad_out,
    double *hess_out)
{
    if (wfn_opt) {
        return aim_eval_density_batch(ctx, wfn_opt, n_pts, pts, deriv_order, 0, rho_out, grad_out, hess_out,
                                        NULL, NULL, NULL);
    }
    if (!src || !src->eval || n_pts < 0) return AIM_ERR_ARG;
    if (n_pts == 0) return AIM_OK;
    int32_t *pt_status = (int32_t *)malloc((size_t)n_pts * sizeof(int32_t));
    if (!pt_status) return AIM_ERR_NOMEM;
    for (aim_int i = 0; i < n_pts; ++i) pt_status[i] = AIM_OK;
    aim_ias_eval_job jb = {
        src, pts, deriv_order, rho_out, grad_out, hess_out,
        ctx ? ctx->scratch_alloc : NULL, pt_status
    };
    aim_parallel_for(ctx, n_pts, aim_ias_eval_worker, &jb);
    int32_t status = AIM_OK;
    for (aim_int i = 0; i < n_pts; ++i) {
        if (pt_status[i] != AIM_OK) {
            status = pt_status[i];
            break;
        }
    }
    free(pt_status);
    return status;
}

typedef struct aim_ias_leash_ctx {
    aim_topology_ode_ctx base;
    double leash2;
} aim_ias_leash_ctx;

static int32_t aim_ias_leash_guard(void *user, const double x_start[3], const double x_stage[3])
{
    const aim_ias_leash_ctx *lc = (const aim_ias_leash_ctx *)user;
    (void)x_start;
    const double dx = x_stage[0] - x_start[0], dy = x_stage[1] - x_start[1], dz = x_stage[2] - x_start[2];
    return (dx * dx + dy * dy + dz * dz <= lc->leash2) ? 1 : 0;
}

static int32_t aim_ias_trace_bond_path_source(
    const aim_density_source *src,
    const double *bcp_xyz,
    int32_t direction_sign,
    double max_step_bohr,
    int32_t max_steps,
    int32_t *termi_atom_out)
{
    if (!src || !src->eval || !src->center_xyz || src->n_centers < 2 || !bcp_xyz ||
        max_steps < 2 || max_step_bohr <= 0.0 || !termi_atom_out) {
        return AIM_ERR_ARG;
    }
    const int32_t nat = src->n_centers;
    size_t n_scr = (src->n_scratch > 0) ? (size_t)src->n_scratch : 1u;
    double *scratch = (double *)malloc(n_scr * sizeof(double));
    double *att_xyz = (double *)malloc((size_t)(3 * nat) * sizeof(double));
    if (!scratch || !att_xyz) {
        free(scratch);
        free(att_xyz);
        return AIM_ERR_NOMEM;
    }

    double u = 1.0;
    for (int32_t a = 0; a < nat; ++a) {
        for (int32_t b = 0; b < a; ++b) {
            double dx = src->center_xyz[3 * a + 0] - src->center_xyz[3 * b + 0];
            double dy = src->center_xyz[3 * a + 1] - src->center_xyz[3 * b + 1];
            double dz = src->center_xyz[3 * a + 2] - src->center_xyz[3 * b + 2];
            double d = sqrt(dx * dx + dy * dy + dz * dz);
            if (d < u && d > 1e-4) u = d;
        }
    }

    for (int32_t a = 0; a < nat; ++a) {
        const double *nuc = &src->center_xyz[3 * a];
        double min_nn = 1e30;
        for (int32_t b = 0; b < nat; ++b) {
            if (a == b) continue;
            double dx = nuc[0] - src->center_xyz[3 * b + 0];
            double dy = nuc[1] - src->center_xyz[3 * b + 1];
            double dz = nuc[2] - src->center_xyz[3 * b + 2];
            double d = sqrt(dx * dx + dy * dy + dz * dz);
            if (d < min_nn) min_nn = d;
        }
        double leash = 0.20 * min_nn;
        if (leash > 0.25 * u) leash = 0.25 * u;
        if (leash < 0.005 * u) leash = 0.005 * u;

        double cur_a[3] = {nuc[0], nuc[1], nuc[2]};
        double rho_c = 0.0, g_c[3] = {0.0}, u_c[3] = {0.0}, gn_c = 0.0;
        aim_ias_leash_ctx lctx = {{src, scratch}, leash * leash};
        const aim_ode3_problem lprob = {aim_topology_jet_cb, aim_ias_leash_guard, &lctx, +1, 1e-12};
        if (aim_ode3_eval_unit(&lprob, cur_a, u_c, &rho_c, g_c, &gn_c, NULL) == AIM_OK) {
            double h = (0.25 * leash < 0.015 * u) ? (0.25 * leash) : 0.015 * u;
            int32_t rej = 0, rleft = 0;
            const aim_ode3_ctrl lctrl = {
                1e-6 * fmax(leash, 1e-3), 0.0, 0.0, 1e-6 * u,
                fmin(0.25 * leash, 0.02 * u), 0.0, 1e-12, 3.0, 3, 2, 0, 1, 0
            };
            for (int it = 0; it < 120; ++it) {
                if (gn_c < 1e-12) break;
                if (aim_ode3_advance(
                        &lprob, &lctrl, nuc, cur_a, &rho_c, g_c, &gn_c, u_c,
                        &h, &rej, &rleft, NULL, NULL, NULL, NULL) != AIM_OK) {
                    break;
                }
            }
        }
        att_xyz[3 * a + 0] = cur_a[0];
        att_xyz[3 * a + 1] = cur_a[1];
        att_xyz[3 * a + 2] = cur_a[2];
    }

    double rho_b = 0.0, g_b[3] = {0.0}, H[9] = {0.0}, eigs[3] = {0.0}, V[9] = {0.0};
    int32_t rc_h = src->eval(src->user, bcp_xyz, 2, scratch, &rho_b, g_b, H);
    if (rc_h != AIM_OK) {
        free(scratch);
        free(att_xyz);
        return rc_h;
    }
    aim_jacobi_sym(3, H, eigs, V);
    double vx = V[0 * 3 + 2], vy = V[1 * 3 + 2], vz = V[2 * 3 + 2];
    if (nat >= 2) {
        double ax = src->center_xyz[3] - src->center_xyz[0];
        double ay = src->center_xyz[4] - src->center_xyz[1];
        double az = src->center_xyz[5] - src->center_xyz[2];
        if (vx * ax + vy * ay + vz * az < 0.0) { vx = -vx; vy = -vy; vz = -vz; }
    }
    double sgn = (direction_sign >= 0) ? 1.0 : -1.0;
    double cur[3] = {
        bcp_xyz[0] + sgn * max_step_bohr * vx,
        bcp_xyz[1] + sgn * max_step_bohr * vy,
        bcp_xyz[2] + sgn * max_step_bohr * vz
    };
    int32_t term_atom = -1;
    double adaptive_step = max_step_bohr;
    int32_t explicit_rejections = 0;
    for (int32_t st = 2; st < max_steps; ++st) {
        double best_d = 1e30;
        int32_t best_a = -1;
        for (int32_t a = 0; a < nat; ++a) {
            double dx = cur[0] - att_xyz[3 * a + 0];
            double dy = cur[1] - att_xyz[3 * a + 1];
            double dz = cur[2] - att_xyz[3 * a + 2];
            double d = sqrt(dx * dx + dy * dy + dz * dz);
            if (d < best_d) { best_d = d; best_a = a; }
        }
        if (best_d < 1.5 * max_step_bohr) {
            term_atom = best_a;
            break;
        }
        double next[3], accepted_step = 0.0;
        const int32_t rc_adv = aim_topology_flow_advance(
            src, scratch, cur, 1, max_step_bohr, &adaptive_step,
            &explicit_rejections, next, &accepted_step);
        if (rc_adv != AIM_OK) break;
        (void)accepted_step;
        memcpy(cur, next, sizeof(cur));
    }

    free(scratch);
    free(att_xyz);
    *termi_atom_out = term_atom;
    return AIM_OK;
}

static int aim_ias_eval_res_jac(
    aim_ctx *ctx,
    const aim_density_source *src,
    const aim_wfn *wfn_opt,
    aim_ias_col_ws *ws,
    const double *c_vec,
    int want_jac,
    double *f_out,       /* [n_col + n_par] */
    double *J_out,       /* [(n_col + n_par) * n_par] nullable */
    double *rms_cos_out)
{
    const int32_t n_col = ws->n_col;
    const int32_t n_par = ws->n_par;
    const int32_t n_rows = n_col + n_par;

    ws->status = AIM_OK;
    for (int32_t q = 0; q < n_col; ++q) {
        const double *b_th = ws->B_th + (size_t)q * (size_t)n_par;
        double th = 0.0;
        for (int32_t k = 0; k < n_par; ++k) th += b_th[k] * c_vec[k];
        if (!(th > 1e-5 && th < (AIM_PI - 1e-4))) {
            return 0; /* step left valid polar cone */
        }
        double st = sin(th), ct = cos(th);
        const double *er = ws->erho_c + 3 * q;
        double ux = st * er[0] + ct * ws->ez[0];
        double uy = st * er[1] + ct * ws->ez[1];
        double uz = st * er[2] + ct * ws->ez[2];
        ws->P_buf[3 * q + 0] = ws->R_c[0] + ws->r_c[q] * ux;
        ws->P_buf[3 * q + 1] = ws->R_c[1] + ws->r_c[q] * uy;
        ws->P_buf[3 * q + 2] = ws->R_c[2] + ws->r_c[q] * uz;
    }

    int32_t d_ord = want_jac ? 2 : 1;
    int32_t rc_dens = aim_ias_eval_source_batch(
        ctx, src, wfn_opt, (aim_int)n_col, ws->P_buf, d_ord,
        ws->rho_buf, ws->grd_buf, want_jac ? ws->hes_buf : NULL);
    if (rc_dens != AIM_OK) {
        ws->status = rc_dens; /* the caller tells a failed evaluation from a step that left the polar cone */
        return 0;
    }

    if (want_jac && J_out) {
        memset(J_out, 0, (size_t)n_rows * (size_t)n_par * sizeof(double));
    }

    double sum_cos2 = 0.0;
    for (int32_t q = 0; q < n_col; ++q) {
        const double *b_th  = ws->B_th  + (size_t)q * (size_t)n_par;
        const double *b_tht = ws->B_tht + (size_t)q * (size_t)n_par;
        const double *b_thp = ws->B_thp + (size_t)q * (size_t)n_par;

        double th = 0.0, tht = 0.0, thp = 0.0;
        for (int32_t k = 0; k < n_par; ++k) {
            th  += b_th[k]  * c_vec[k];
            tht += b_tht[k] * c_vec[k];
            thp += b_thp[k] * c_vec[k];
        }
        double st = sin(th), ct = cos(th);
        double rv = ws->r_c[q], rpv = ws->rp_c[q];
        const double *er = ws->erho_c + 3 * q;
        const double *ep = ws->ephi_c + 3 * q;

        double u_v[3]  = {st * er[0] + ct * ws->ez[0], st * er[1] + ct * ws->ez[1], st * er[2] + ct * ws->ez[2]};
        double ut_v[3] = {ct * er[0] - st * ws->ez[0], ct * er[1] - st * ws->ez[1], ct * er[2] - st * ws->ez[2]};
        double Pt[3]   = {rpv * u_v[0] + rv * tht * ut_v[0], rpv * u_v[1] + rv * tht * ut_v[1], rpv * u_v[2] + rv * tht * ut_v[2]};
        double Pp[3]   = {rv * thp * ut_v[0] + rv * st * ep[0], rv * thp * ut_v[1] + rv * st * ep[1], rv * thp * ut_v[2] + rv * st * ep[2]};

        double N_v[3];
        aim_v3_cross(Pt, Pp, N_v);
        double Nn = sqrt(aim_v3_dot(N_v, N_v));
        if (Nn < 1e-15) Nn = 1e-15;
        double n_hat[3] = {N_v[0] / Nn, N_v[1] / Nn, N_v[2] / Nn};

        double rho_q = (ws->rho_buf[q] > 1e-30) ? ws->rho_buf[q] : 1e-30;
        const double *g_q = ws->grd_buf + 3 * q;
        double gn = sqrt(aim_v3_dot(g_q, g_q));
        if (gn < 1e-15) gn = 1e-15;
        double g_hat[3] = {g_q[0] / gn, g_q[1] / gn, g_q[2] / gn};

        const double rw = ws->ring_w ? ws->ring_w[q] : 1.0;
        double w_q = rw * pow(rho_q, 0.15);
        double g_dot_n = aim_v3_dot(g_hat, n_hat);
        f_out[q] = w_q * g_dot_n;
        sum_cos2 += g_dot_n * g_dot_n;

        if (want_jac && J_out) {
            const double *H_q = ws->hes_buf + 9 * q;
            double r_ut[3] = {rv * ut_v[0], rv * ut_v[1], rv * ut_v[2]};
            double dgrad_dth[3] = {
                H_q[0] * r_ut[0] + H_q[1] * r_ut[1] + H_q[2] * r_ut[2],
                H_q[3] * r_ut[0] + H_q[4] * r_ut[1] + H_q[5] * r_ut[2],
                H_q[6] * r_ut[0] + H_q[7] * r_ut[1] + H_q[8] * r_ut[2]
            };
            double proj_dg = aim_v3_dot(g_hat, dgrad_dth);
            double dg_hat_dth[3] = {
                (dgrad_dth[0] - g_hat[0] * proj_dg) / gn,
                (dgrad_dth[1] - g_hat[1] * proj_dg) / gn,
                (dgrad_dth[2] - g_hat[2] * proj_dg) / gn
            };
            double dw_dth = rw * 0.15 * pow(rho_q, -0.85) * aim_v3_dot(g_q, r_ut);

            double dPt_dth[3] = {
                rpv * ut_v[0] - rv * tht * u_v[0],
                rpv * ut_v[1] - rv * tht * u_v[1],
                rpv * ut_v[2] - rv * tht * u_v[2]
            };
            double dPp_dth[3] = {
                -rv * thp * u_v[0] + rv * ct * ep[0],
                -rv * thp * u_v[1] + rv * ct * ep[1],
                -rv * thp * u_v[2] + rv * ct * ep[2]
            };
            double c1[3], c2[3], dN_dth[3], dN_dtht[3], dN_dthp[3];
            aim_v3_cross(dPt_dth, Pp, c1);
            aim_v3_cross(Pt, dPp_dth, c2);
            dN_dth[0] = c1[0] + c2[0]; dN_dth[1] = c1[1] + c2[1]; dN_dth[2] = c1[2] + c2[2];
            aim_v3_cross(r_ut, Pp, dN_dtht);
            aim_v3_cross(Pt, r_ut, dN_dthp);

            double pn_th  = aim_v3_dot(n_hat, dN_dth);
            double pn_tht = aim_v3_dot(n_hat, dN_dtht);
            double pn_thp = aim_v3_dot(n_hat, dN_dthp);

            double dn_th[3]  = {(dN_dth[0]  - n_hat[0] * pn_th)  / Nn, (dN_dth[1]  - n_hat[1] * pn_th)  / Nn, (dN_dth[2]  - n_hat[2] * pn_th)  / Nn};
            double dn_tht[3] = {(dN_dtht[0] - n_hat[0] * pn_tht) / Nn, (dN_dtht[1] - n_hat[1] * pn_tht) / Nn, (dN_dtht[2] - n_hat[2] * pn_tht) / Nn};
            double dn_thp[3] = {(dN_dthp[0] - n_hat[0] * pn_thp) / Nn, (dN_dthp[1] - n_hat[1] * pn_thp) / Nn, (dN_dthp[2] - n_hat[2] * pn_thp) / Nn};

            double df_dth  = dw_dth * g_dot_n + w_q * (aim_v3_dot(dg_hat_dth, n_hat) + aim_v3_dot(g_hat, dn_th));
            double df_dtht = w_q * aim_v3_dot(g_hat, dn_tht);
            double df_dthp = w_q * aim_v3_dot(g_hat, dn_thp);

            double *J_row = J_out + (size_t)q * (size_t)n_par;
            for (int32_t k = 0; k < n_par; ++k) {
                J_row[k] = df_dth * b_th[k] + df_dtht * b_tht[k] + df_dthp * b_thp[k];
            }
        }
    }

    for (int32_t k = 0; k < n_par; ++k) {
        f_out[n_col + k] = ws->reg_w[k] * c_vec[k];
        if (want_jac && J_out) {
            J_out[(size_t)(n_col + k) * (size_t)n_par + (size_t)k] = ws->reg_w[k];
        }
    }

    if (rms_cos_out) {
        *rms_cos_out = sqrt(sum_cos2 / (double)n_col);
    }
    return 1;
}

AIM_INTERNAL void aim_ias_patch_geometry_free(aim_ias_patch_geometry *geom)
{
    if (!geom) return;
    free(geom->Pq_ias);
    free(geom->Nq_ias);
    free(geom->Pq_cap);
    free(geom->Nq_cap);
    free(geom->Pq_exp);
    free(geom->Nq_exp);
    memset(geom, 0, sizeof(*geom));
}

static double aim_ias_eval_s_rim(
    const aim_ias_mode *modes, const double *c_vec, int32_t n_par, double phi)
{
    double s_val = 0.0;
    for (int32_t k = 0; k < n_par; ++k) {
        int32_t m = modes[k].m;
        double ang = 1.0;
        if (modes[k].kind == 1) ang = cos((double)m * phi);
        else if (modes[k].kind == 2) ang = sin((double)m * phi);
        s_val += c_vec[k] * ang;
    }
    if (s_val < 1e-5) s_val = 1e-5;
    if (s_val > AIM_PI - 1e-4) s_val = AIM_PI - 1e-4;
    return s_val;
}

static int32_t aim_zode_cheb_probe(double x, double *f_out, void *user)
{
    int32_t deg = *(const int32_t *)user;
    double cx = (x < -1.0) ? -1.0 : ((x > 1.0) ? 1.0 : x);
    f_out[0] = cos((double)deg * acos(cx));
    return AIM_OK;
}

static int32_t aim_ias_solve_patch_impl(
    aim_ctx *ctx,
    const aim_density_source *source,
    const aim_wfn *wfn_opt,
    int32_t atom_cup,
    int32_t atom_other,
    double r_ball_bohr,
    int32_t n_cheb,
    int32_t m_fourier,
    aim_ias_patch_geometry *geom_out)
{
    if (!geom_out) return AIM_ERR_ARG;
    memset(geom_out, 0, sizeof(*geom_out));

    int32_t n_centers = wfn_opt ? wfn_opt->n_atoms : (source ? source->n_centers : 0);
    const double *center_xyz = wfn_opt ? wfn_opt->atom_xyz : (source ? source->center_xyz : NULL);
    if ((!wfn_opt && (!source || !source->eval)) || !center_xyz || n_centers < 2 ||
        atom_cup < 0 || atom_cup >= n_centers || atom_other < 0 || atom_other >= n_centers ||
        atom_cup == atom_other) {
        return AIM_ERR_ARG;
    }

    const int32_t req_nt = (n_cheb <= 0 || aim_ctx_param_is_set_key(ctx, "ias.n_cheb"))
        ? (int32_t)aim_ctx_param_i64_or(ctx, "ias.n_cheb", n_cheb > 0 ? n_cheb : 8) : n_cheb;
    const int32_t req_mp = (m_fourier < 0 || aim_ctx_param_is_set_key(ctx, "ias.m_fourier"))
        ? (int32_t)aim_ctx_param_i64_or(ctx, "ias.m_fourier", m_fourier >= 0 ? m_fourier : 2) : m_fourier;
    const int32_t nt = (req_nt < 2) ? 2 : ((req_nt > 64) ? 64 : req_nt);
    const int32_t mp = (req_mp < 0) ? 0 : ((req_mp > 64) ? 64 : req_mp);

    const double *R_c = &center_xyz[3 * atom_cup];
    const double *R_o = &center_xyz[3 * atom_other];
    double v_co[3] = {R_o[0] - R_c[0], R_o[1] - R_c[1], R_o[2] - R_c[2]};
    double d_ab = sqrt(aim_v3_dot(v_co, v_co));
    if (d_ab < 1e-6) return AIM_ERR_ARG;

    /* 1. Refine the (3,-1) BCP along the interatomic segment (zero ODEs) */
    double seg_pts[25 * 3];
    double seg_rho[25];
    for (int i = 0; i < 25; ++i) {
        double t = 0.08 + (0.84 * (double)i) / 24.0;
        seg_pts[3 * i + 0] = R_c[0] + t * v_co[0];
        seg_pts[3 * i + 1] = R_c[1] + t * v_co[1];
        seg_pts[3 * i + 2] = R_c[2] + t * v_co[2];
    }
    int32_t rc_seg = aim_ias_eval_source_batch(ctx, source, wfn_opt, 25, seg_pts, 0, seg_rho, NULL, NULL);
    if (rc_seg != AIM_OK) return rc_seg;
    /* A density maximum between the pair, such as the non-nuclear maximum midway in Li2 or a third atom on the
     * segment, leaves no single surface between the two atoms: each of them meets that maximum instead, at a saddle
     * of its own, and which of those saddles the smallest sample below would pick can be decided by rounding. The
     * rule is that the bond path of the saddle found must join the two atoms (below). Two minima of the density
     * along the segment refuse the pair already, before any saddle is chosen (the maximum of each atom may lie on the
     * segment, as for hydrogen, but only one minimum lies between them); 25 samples can miss a narrow maximum. */
    int n_min = 0;
    for (int i = 1; i + 1 < 25; ++i) {
        if (seg_rho[i] < seg_rho[i - 1] && seg_rho[i] <= seg_rho[i + 1]) ++n_min;
    }
    if (n_min >= 2) return AIM_ERR_UNSUPPORTED;
    int min_i = 0;
    for (int i = 1; i < 25; ++i) {
        if (seg_rho[i] < seg_rho[min_i]) min_i = i;
    }
    aim_cp cp;
    int32_t rc_cp = wfn_opt ? aim_refine_and_certify_cp(wfn_opt, &seg_pts[3 * min_i], 1e-4, &cp)
                            : aim_cps_refine_certify_source(source, &seg_pts[3 * min_i], 1e-4, &cp);
    if (rc_cp != AIM_OK && rc_cp != AIM_ERR_CONVERGE) return rc_cp;
    double bcp[3] = {cp.xyz[0], cp.xyz[1], cp.xyz[2]};
    double r0_vec[3] = {bcp[0] - R_c[0], bcp[1] - R_c[1], bcp[2] - R_c[2]};
    double r0 = sqrt(aim_v3_dot(r0_vec, r0_vec));

    if (rc_cp != AIM_OK || cp.type != AIM_CP_BOND || r0 <= 1e-4 || r0 >= 1.2 * d_ab) {
        static const double t_try[5] = {0.50, 0.35, 0.65, 0.25, 0.75};
        int found_bcp = 0;
        for (int k = 0; k < 5; ++k) {
            double sd[3] = {R_c[0] + t_try[k] * v_co[0], R_c[1] + t_try[k] * v_co[1], R_c[2] + t_try[k] * v_co[2]};
            aim_cp cand;
            int32_t crc = wfn_opt ? aim_refine_and_certify_cp(wfn_opt, sd, 1e-4, &cand)
                                  : aim_cps_refine_certify_source(source, sd, 1e-4, &cand);
            if (crc == AIM_OK && cand.type == AIM_CP_BOND) {
                double dv[3] = {cand.xyz[0] - R_c[0], cand.xyz[1] - R_c[1], cand.xyz[2] - R_c[2]};
                double dr = sqrt(aim_v3_dot(dv, dv));
                if (dr > 1e-4 && dr < 1.2 * d_ab) {
                    cp = cand;
                    bcp[0] = cand.xyz[0]; bcp[1] = cand.xyz[1]; bcp[2] = cand.xyz[2];
                    r0_vec[0] = dv[0]; r0_vec[1] = dv[1]; r0_vec[2] = dv[2];
                    r0 = dr;
                    found_bcp = 1;
                    break;
                }
            }
        }
        /* no bond saddle between the atoms (across a ring the first point refined is the ring point): no surface */
        if (!found_bcp && (rc_cp != AIM_OK || cp.type != AIM_CP_BOND || r0 <= 1e-4 || r0 >= 1.5 * d_ab)) {
            return AIM_ERR_CONVERGE;
        }
    }

    {
        /* the saddle must join the two atoms: its bond path ends at both of them */
        const double step = aim_ctx_param_is_set_key(ctx, "cp.path_max_step")
            ? aim_ctx_param_f64_or(ctx, "cp.path_max_step", 0.02) : 0.02;
        int32_t max_steps = (int32_t)(4.0 * d_ab / step) + 50;
        if (aim_ctx_param_is_set_key(ctx, "cp.path_max_steps")) {
            int32_t pms = (int32_t)aim_ctx_param_i64_or(ctx, "cp.path_max_steps", max_steps);
            if (pms > max_steps) max_steps = pms;
        }
        int32_t end_plus = -1, end_minus = -1;
        if (wfn_opt) {
            double *path = (double *)malloc((size_t)(3 * max_steps) * sizeof(double));
            if (!path) return AIM_ERR_NOMEM;
            int32_t n_plus = aim_trace_bond_path(wfn_opt, bcp, 1, step, max_steps, path, &end_plus);
            int32_t n_minus = aim_trace_bond_path(wfn_opt, bcp, -1, step, max_steps, path, &end_minus);
            free(path);
            if (n_plus < 0 || n_minus < 0) return n_plus < 0 ? n_plus : n_minus;
        } else {
            int32_t rc_bp = aim_ias_trace_bond_path_source(source, bcp, 1, step, max_steps, &end_plus);
            if (rc_bp == AIM_OK) {
                rc_bp = aim_ias_trace_bond_path_source(source, bcp, -1, step, max_steps, &end_minus);
            }
            if (rc_bp != AIM_OK) return rc_bp;
        }
        if (!((end_plus == atom_cup && end_minus == atom_other) || (end_plus == atom_other && end_minus == atom_cup))) {
            return AIM_ERR_UNSUPPORTED;
        }
    }

    double use_rball = (r_ball_bohr <= 0.0 || aim_ctx_param_is_set_key(ctx, "ias.r_ball"))
        ? aim_ctx_param_f64_or(ctx, "ias.r_ball", r_ball_bohr) : r_ball_bohr;
    double r_ball = (use_rball > 0.0) ? use_rball : 4.8;
    if (r_ball < 1.25 * r0) r_ball = 1.25 * r0;

    double ez[3] = {r0_vec[0] / r0, r0_vec[1] / r0, r0_vec[2] / r0};

    /* 2. Certify exact mirror equivalence between atom_cup and atom_other; when the mirror
     *    plane bisects R_c -> bcp orthogonally, the flat mirror disk is the exact IAS (n_iters = 0). */
    int32_t mirror_exact = 0;
    {
        const int32_t c1_param = (ctx && aim_ctx_param_is_set_key(ctx, "basin.c1_symmetry"))
            ? (aim_ctx_param_i64_or(ctx, "basin.c1_symmetry", 0) != 0) : 0;
        aim_sym_group grp;
        if (!c1_param && aim_sym_detect_source(ctx, source, &grp) == AIM_OK) {
            double mir_n[3], mir_mid[3];
            if (aim_sym_pair_is_mirror_equivalent(&grp, source->center_xyz, atom_cup, atom_other, mir_n, mir_mid)) {
                aim_sym_project_point_to_group(&grp, bcp, bcp);
                double d_plane = fabs((bcp[0] - mir_mid[0]) * mir_n[0] +
                                      (bcp[1] - mir_mid[1]) * mir_n[1] +
                                      (bcp[2] - mir_mid[2]) * mir_n[2]);
                double align = fabs(ez[0] * mir_n[0] + ez[1] * mir_n[1] + ez[2] * mir_n[2]);
                if (d_plane <= 1e-5 && fabs(align - 1.0) <= 1e-5) {
                    mirror_exact = 1;
                    r0_vec[0] = bcp[0] - R_c[0]; r0_vec[1] = bcp[1] - R_c[1]; r0_vec[2] = bcp[2] - R_c[2];
                    r0 = sqrt(aim_v3_dot(r0_vec, r0_vec));
                    ez[0] = r0_vec[0] / r0; ez[1] = r0_vec[1] / r0; ez[2] = r0_vec[2] / r0;
                }
            }
            aim_sym_group_free(&grp);
        }
    }

    double uref[3] = {fabs(ez[0]) < 0.9 ? 1.0 : 0.0, fabs(ez[0]) < 0.9 ? 0.0 : 1.0, 0.0};
    double ey[3], ex[3];
    aim_v3_cross(ez, uref, ey);
    double eyn = sqrt(aim_v3_dot(ey, ey));
    ey[0] /= eyn; ey[1] /= eyn; ey[2] /= eyn;
    aim_v3_cross(ey, ez, ex);
    double exn = sqrt(aim_v3_dot(ex, ex));
    ex[0] /= exn; ex[1] /= exn; ex[2] /= exn;

    int32_t nq_t = (int32_t)aim_ctx_param_i64_or(ctx, "ias.n_polar", 24);
    int32_t nq_p = (int32_t)aim_ctx_param_i64_or(ctx, "ias.n_azimuth", 32);
    if (nq_t < 4) nq_t = 4;
    if (nq_t > 512) nq_t = 512;
    if (nq_p < 4) nq_p = 4;
    if (nq_p > 1024) nq_p = 1024;
    int32_t nq_tot = 0;

    int32_t n_par = nt * (1 + 2 * mp);
    aim_ias_mode *modes = (aim_ias_mode *)calloc((size_t)n_par, sizeof(aim_ias_mode));
    double *c_vec  = (double *)calloc((size_t)n_par, sizeof(double));
    double *xtq    = NULL;   /* the rule of the integrals: area, flux, spherical cap */
    double *wtq    = NULL;
    double *xte    = NULL;   /* the rule of the exported mesh: ias.n_polar Gauss nodes */
    double *wte    = NULL;
    double *Pq_ias = NULL;
    double *Nq_ias = NULL;
    double *Pq_cap = NULL;
    double *Nq_cap = NULL;
    double *Pq_exp = NULL;
    double *Nq_exp = NULL;
    int32_t nq_int = 0;
    int32_t nq_exp = 0;

    int32_t status = AIM_OK;
    if (!modes || !c_vec) {
        status = AIM_ERR_NOMEM;
        goto cleanup_outer;
    }

    {
        int32_t idx = 0;
        for (int32_t n = 0; n < nt; ++n) {
            modes[idx].n = n; modes[idx].m = 0; modes[idx].kind = 0;
            ++idx;
        }
        for (int32_t n = 0; n < nt; ++n) {
            for (int32_t m = 1; m <= mp; ++m) {
                modes[idx].n = n; modes[idx].m = m; modes[idx].kind = 1; ++idx;
                modes[idx].n = n; modes[idx].m = m; modes[idx].kind = 2; ++idx;
            }
        }
    }

    int32_t n_iters = 0;
    double rms_cos = 0.0;

    /* 3. Curved Chebyshev-Fourier Analytical-Hessian Gauss-Newton Collocation */
    if (!mirror_exact) {
        int32_t col_deg = nt + 6;
        const aim_quad_1d_opts col_opts = {1e-12, 1e-12, 32, 6, 0, 0, NULL};
        int32_t nt_c = 0;
        double *xtc = NULL, *wtc = NULL;
        status = aim_quad_build_rule_1d(ctx, -1.0, 1.0, 1, aim_zode_cheb_probe, &col_deg,
                                        &col_opts, &nt_c, &xtc, &wtc, NULL);
        if (status != AIM_OK || nt_c <= 0) {
            free(xtc); free(wtc);
            if (status == AIM_OK) status = AIM_ERR_CONVERGE;
            goto cleanup_outer;
        }
        int32_t np_c_max = (2 * mp + 8 < 16) ? 16 : (2 * mp + 8);
        int32_t np_c_min = (2 * mp + 2 < 6) ? 6 : (2 * mp + 2);
        if (np_c_min > np_c_max) np_c_min = np_c_max;

        int32_t *col_np = (int32_t *)calloc((size_t)nt_c, sizeof(int32_t));
        if (!col_np) {
            free(xtc); free(wtc);
            status = AIM_ERR_NOMEM;
            goto cleanup_outer;
        }
        int32_t n_col = 0;
        for (int32_t it = 0; it < nt_c; ++it) {
            double u_c = 0.5 * (xtc[it] + 1.0);
            double tau = sqrt(fmax(1e-30, u_c));
            int32_t rnp = 2 * (int32_t)ceil(0.5 * (double)np_c_max * tau);
            if (rnp < np_c_min) rnp = np_c_min;
            if (rnp > np_c_max) rnp = np_c_max;
            col_np[it] = rnp;
            n_col += rnp;
        }
        int32_t n_rows = n_col + n_par;

        aim_ias_col_ws ws;
        memset(&ws, 0, sizeof(ws));
        ws.n_col = n_col;
        ws.n_par = n_par;
        ws.R_c[0] = R_c[0]; ws.R_c[1] = R_c[1]; ws.R_c[2] = R_c[2];
        ws.ez[0]  = ez[0];  ws.ez[1]  = ez[1];  ws.ez[2]  = ez[2];

        ws.r_c        = (double *)calloc((size_t)n_col, sizeof(double));
        ws.rp_c       = (double *)calloc((size_t)n_col, sizeof(double));
        ws.erho_c     = (double *)calloc((size_t)(3 * n_col), sizeof(double));
        ws.ephi_c     = (double *)calloc((size_t)(3 * n_col), sizeof(double));
        ws.B_th       = (double *)calloc((size_t)n_col * (size_t)n_par, sizeof(double));
        ws.B_tht      = (double *)calloc((size_t)n_col * (size_t)n_par, sizeof(double));
        ws.B_thp      = (double *)calloc((size_t)n_col * (size_t)n_par, sizeof(double));
        ws.reg_w      = (double *)calloc((size_t)n_par, sizeof(double));
        ws.ring_w     = (double *)calloc((size_t)n_col, sizeof(double));
        ws.P_buf      = (double *)calloc((size_t)(3 * n_col), sizeof(double));
        ws.rho_buf    = (double *)calloc((size_t)n_col, sizeof(double));
        ws.grd_buf    = (double *)calloc((size_t)(3 * n_col), sizeof(double));
        ws.hes_buf    = (double *)calloc((size_t)(9 * n_col), sizeof(double));
        double *f_vec = (double *)calloc((size_t)n_rows, sizeof(double));
        double *f_try = (double *)calloc((size_t)n_rows, sizeof(double));
        double *J_mat = (double *)calloc((size_t)n_rows * (size_t)n_par, sizeof(double));
        double *A_spd = (double *)calloc((size_t)n_par * (size_t)n_par, sizeof(double));
        double *rhs   = (double *)calloc((size_t)n_par, sizeof(double));
        double *dc    = (double *)calloc((size_t)n_par, sizeof(double));
        double *c_try = (double *)calloc((size_t)n_par, sizeof(double));

        if (!ws.r_c || !ws.rp_c || !ws.erho_c || !ws.ephi_c ||
            !ws.B_th || !ws.B_tht || !ws.B_thp || !ws.reg_w || !ws.ring_w || !ws.P_buf ||
            !ws.rho_buf || !ws.grd_buf || !ws.hes_buf || !f_vec || !f_try ||
            !J_mat || !A_spd || !rhs || !dc || !c_try) {
            free(xtc); free(wtc); free(col_np); free(ws.r_c); free(ws.rp_c); free(ws.erho_c); free(ws.ephi_c);
            free(ws.B_th); free(ws.B_tht); free(ws.B_thp); free(ws.reg_w); free(ws.ring_w); free(ws.P_buf);
            free(ws.rho_buf); free(ws.grd_buf); free(ws.hes_buf); free(f_vec); free(f_try);
            free(J_mat); free(A_spd); free(rhs); free(dc); free(c_try);
            status = AIM_ERR_NOMEM;
            goto cleanup_outer;
        }

        double log_rat = log(r_ball / r0);
        for (int32_t k = 0; k < n_par; ++k) {
            double nn = (double)modes[k].n;
            double mm = (double)modes[k].m;
            ws.reg_w[k] = 1e-6 * (nn * nn + mm * mm);
        }

        double T_b[64], dT_b[64];
        int32_t q = 0;
        for (int32_t it = 0; it < nt_c; ++it) {
            double u_c = 0.5 * (xtc[it] + 1.0);
            double w_u = 0.5 * wtc[it];
            double tau = sqrt(fmax(1e-30, u_c));
            double rv  = r0 * exp(log_rat * u_c);
            double rpv = rv * (2.0 * log_rat * tau);
            aim_cheb_tau(nt, tau, T_b, dT_b);
            const int32_t rnp = col_np[it];
            const double rw_val = sqrt((double)n_col * w_u / (double)rnp);

            for (int32_t ip = 0; ip < rnp; ++ip, ++q) {
                double phi = AIM_TWO_PI * ((double)ip + 0.5) / (double)rnp;
                double cp_v = cos(phi), sp_v = sin(phi);
                ws.r_c[q]  = rv;
                ws.rp_c[q] = rpv;
                ws.ring_w[q] = rw_val;
                ws.erho_c[3 * q + 0] = cp_v * ex[0] + sp_v * ey[0];
                ws.erho_c[3 * q + 1] = cp_v * ex[1] + sp_v * ey[1];
                ws.erho_c[3 * q + 2] = cp_v * ex[2] + sp_v * ey[2];
                ws.ephi_c[3 * q + 0] = -sp_v * ex[0] + cp_v * ey[0];
                ws.ephi_c[3 * q + 1] = -sp_v * ex[1] + cp_v * ey[1];
                ws.ephi_c[3 * q + 2] = -sp_v * ex[2] + cp_v * ey[2];

                double *b_th  = ws.B_th  + (size_t)q * (size_t)n_par;
                double *b_tht = ws.B_tht + (size_t)q * (size_t)n_par;
                double *b_thp = ws.B_thp + (size_t)q * (size_t)n_par;
                for (int32_t k = 0; k < n_par; ++k) {
                    int32_t n = modes[k].n;
                    int32_t m = modes[k].m;
                    double ang = 1.0, dang = 0.0;
                    if (modes[k].kind == 1) {
                        ang  = cos((double)m * phi);
                        dang = -(double)m * sin((double)m * phi);
                    } else if (modes[k].kind == 2) {
                        ang  = sin((double)m * phi);
                        dang = +(double)m * cos((double)m * phi);
                    }
                    b_th[k]  = tau * T_b[n] * ang;
                    b_tht[k] = (T_b[n] + tau * dT_b[n]) * ang;
                    b_thp[k] = tau * T_b[n] * dang;
                }
            }
        }

        double ratio0 = r0 / r_ball;
        if (ratio0 > 0.95) ratio0 = 0.95;
        c_vec[0] = acos(ratio0);

        double lam = 1e-3;
        if (!aim_ias_eval_res_jac(ctx, source, wfn_opt, &ws, c_vec, 1, f_vec, J_mat, &rms_cos)) {
            status = (ws.status != AIM_OK) ? ws.status : AIM_ERR_CONVERGE;
        } else {
            double cost = 0.0;
            status = aim_ddot(n_rows, f_vec, f_vec, &cost);
            if (status == AIM_OK) cost *= 0.5;

            for (int32_t iter = 1; iter <= 35 && status == AIM_OK; ++iter) {
                n_iters = iter;
                status = aim_dgemm(1, 0, n_par, n_par, n_rows, 1.0, J_mat, J_mat, 0.0, A_spd);
                if (status != AIM_OK) break;
                for (int32_t k = 0; k < n_par; ++k) {
                    A_spd[(size_t)k * (size_t)n_par + (size_t)k] += lam + 1e-12;
                }
                status = aim_dgemv(1, n_rows, n_par, -1.0, J_mat, f_vec, 0.0, rhs);
                if (status != AIM_OK) break;
                if (aim_cholesky_solve(n_par, 1, A_spd, rhs, dc) != AIM_OK) {
                    lam *= 10.0;
                    if (lam > 1e8) break;
                    continue;
                }
                double dc_norm = 0.0;
                status = aim_dnrm2(n_par, dc, &dc_norm);
                if (status == AIM_OK) status = aim_dcopy(n_par, c_vec, c_try);
                if (status == AIM_OK) status = aim_daxpy(n_par, 1.0, dc, c_try);
                if (status != AIM_OK) break;
                if (dc_norm < 1e-10) break;

                double rms_try = 0.0;
                const int try_ok = aim_ias_eval_res_jac(ctx, source, wfn_opt, &ws, c_try, 0, f_try, NULL, &rms_try);
                if (ws.status != AIM_OK) {
                    status = ws.status;
                    break;
                }
                if (try_ok) {
                    double cost_try = 0.0;
                    status = aim_ddot(n_rows, f_try, f_try, &cost_try);
                    if (status != AIM_OK) break;
                    cost_try *= 0.5;
                    if (cost_try < cost) {
                        status = aim_dcopy(n_par, c_try, c_vec);
                        if (status != AIM_OK) break;
                        lam = (lam * 0.35 > 1e-8) ? (lam * 0.35) : 1e-8;
                        if (!aim_ias_eval_res_jac(ctx, source, wfn_opt, &ws, c_vec, 1, f_vec, J_mat, &rms_cos)) {
                            status = (ws.status != AIM_OK) ? ws.status : AIM_ERR_CONVERGE;
                            break;
                        }
                        if (fabs(cost - cost_try) < 1e-13 * (1.0 + cost)) {
                            cost = cost_try;
                            break;
                        }
                        cost = cost_try;
                        continue;
                    }
                }
                lam *= 4.0;
                if (lam > 1e8) break;
            }
        }

        free(xtc); free(wtc); free(col_np); free(ws.r_c); free(ws.rp_c); free(ws.erho_c); free(ws.ephi_c);
        free(ws.B_th); free(ws.B_tht); free(ws.B_thp); free(ws.reg_w); free(ws.ring_w); free(ws.P_buf);
        free(ws.rho_buf); free(ws.grd_buf); free(ws.hes_buf); free(f_vec); free(f_try);
        free(J_mat); free(A_spd); free(rhs); free(dc); free(c_try);
        if (status != AIM_OK) goto cleanup_outer;
    }

    /* 4. Equal-area disc IAS quadrature & Kurihara pole-free S_{R_ball} spherical cap.
     * Two sets of nodes are built from the one surface. The area, the flux through the surface and the spherical cap are
     * integrals whose accuracy is a result: they take the rule that the adaptive builder finds for the radial dependence
     * of the surface (nq_int rows; the probe is the Chebyshev series of the surface and of the area element). The mesh
     * that the scene and the file export is another thing, a size that the caller chooses: ias.n_polar x ias.n_azimuth
     * samples (24 x 32 by default), of ias.n_polar Gauss nodes (aim_quad_sample_gauss_n, the one rule of fixed size).
     * Neither set stands in for the other: nq_tot counts the first, nq_exp the second. */
    {
        int32_t disc_deg = (nq_t > 2 * nt + 8) ? nq_t : (2 * nt + 8);
        const aim_quad_1d_opts disc_opts = {1e-12, 1e-12, 64, 8, 0, 0, NULL};
        status = aim_quad_build_rule_1d(ctx, -1.0, 1.0, 1, aim_zode_cheb_probe, &disc_deg,
                                        &disc_opts, &nq_int, &xtq, &wtq, NULL);
        if (status != AIM_OK || nq_int <= 0) {
            if (status == AIM_OK) status = AIM_ERR_CONVERGE;
            goto cleanup_outer;
        }
    }
    status = aim_quad_sample_gauss_n(nq_t, &xte, &wte);
    if (status != AIM_OK) goto cleanup_outer;
    if ((size_t)nq_int > SIZE_MAX / (size_t)nq_p ||
        (size_t)nq_int * (size_t)nq_p > (size_t)INT32_MAX / 3u) {
        status = AIM_ERR_RANGE;
        goto cleanup_outer;
    }
    nq_tot = nq_int * nq_p;
    nq_exp = nq_t * nq_p;
    Pq_ias = (double *)calloc((size_t)(3 * nq_tot), sizeof(double));
    Nq_ias = (double *)calloc((size_t)(3 * nq_tot), sizeof(double));
    Pq_cap = (double *)calloc((size_t)(3 * nq_tot), sizeof(double));
    Nq_cap = (double *)calloc((size_t)(3 * nq_tot), sizeof(double));
    Pq_exp = (double *)calloc((size_t)(3 * nq_exp), sizeof(double));
    Nq_exp = (double *)calloc((size_t)(3 * nq_exp), sizeof(double));
    if (!Pq_ias || !Nq_ias || !Pq_cap || !Nq_cap || !Pq_exp || !Nq_exp) {
        status = AIM_ERR_NOMEM;
        goto cleanup_outer;
    }
    double wpq = AIM_TWO_PI / (double)nq_p;
    double log_rat = log(r_ball / r0);
    double ias_area = 0.0;

    for (int pass = 0; pass < 2; ++pass) {
        /* pass 0: the rule of the integrals, whose area is the surface's; pass 1: the exported mesh */
        const int32_t n_rows = pass == 0 ? nq_int : nq_t;
        const double *x_row = pass == 0 ? xtq : xte;
        const double *w_row = pass == 0 ? wtq : wte;
        double *P_out = pass == 0 ? Pq_ias : Pq_exp;
        double *N_out = pass == 0 ? Nq_ias : Nq_exp;
        double area_pass = 0.0;
        if (mirror_exact) {
            double rho_max2 = fmax(0.0, r_ball * r_ball - r0 * r0);
            double rho_max = sqrt(rho_max2);
            for (int32_t it = 0; it < n_rows; ++it) {
                double u_disc = 0.5 * (x_row[it] + 1.0);
                double w_u = 0.5 * w_row[it];
                double rho_d = rho_max * sqrt(fmax(0.0, u_disc));
                double dA_factor = w_u * wpq * (0.5 * rho_max2);
                for (int32_t ip = 0; ip < nq_p; ++ip) {
                    int32_t q = it * nq_p + ip;
                    double phi = AIM_TWO_PI * ((double)ip + 0.5) / (double)nq_p;
                    double cp_v = cos(phi), sp_v = sin(phi);
                    double er[3] = {cp_v * ex[0] + sp_v * ey[0], cp_v * ex[1] + sp_v * ey[1], cp_v * ex[2] + sp_v * ey[2]};
                    P_out[3 * q + 0] = bcp[0] + rho_d * er[0];
                    P_out[3 * q + 1] = bcp[1] + rho_d * er[1];
                    P_out[3 * q + 2] = bcp[2] + rho_d * er[2];
                    N_out[3 * q + 0] = dA_factor * ez[0];
                    N_out[3 * q + 1] = dA_factor * ez[1];
                    N_out[3 * q + 2] = dA_factor * ez[2];
                    area_pass += dA_factor;
                }
            }
        } else {
            double T_b[64], dT_b[64];
            for (int32_t it = 0; it < n_rows; ++it) {
                double u_disc = 0.5 * (x_row[it] + 1.0);
                double tau = sqrt(fmax(1e-30, u_disc));
                double w_t = (0.5 * w_row[it]) / (2.0 * tau);
                double rv  = r0 * exp(log_rat * u_disc);
                double rpv = rv * (2.0 * log_rat * tau);
                aim_cheb_tau(nt, tau, T_b, dT_b);

                for (int32_t ip = 0; ip < nq_p; ++ip) {
                    int32_t q = it * nq_p + ip;
                    double phi = AIM_TWO_PI * ((double)ip + 0.5) / (double)nq_p;
                    double cp_v = cos(phi), sp_v = sin(phi);
                    double er[3] = {cp_v * ex[0] + sp_v * ey[0], cp_v * ex[1] + sp_v * ey[1], cp_v * ex[2] + sp_v * ey[2]};
                    double ep[3] = {-sp_v * ex[0] + cp_v * ey[0], -sp_v * ex[1] + cp_v * ey[1], -sp_v * ex[2] + cp_v * ey[2]};

                    double S_v = 0.0, St_v = 0.0, Sp_v = 0.0;
                    for (int32_t k = 0; k < n_par; ++k) {
                        int32_t n = modes[k].n;
                        int32_t m = modes[k].m;
                        double ang = 1.0, dang = 0.0;
                        if (modes[k].kind == 1) {
                            ang  = cos((double)m * phi);
                            dang = -(double)m * sin((double)m * phi);
                        } else if (modes[k].kind == 2) {
                            ang  = sin((double)m * phi);
                            dang = +(double)m * cos((double)m * phi);
                        }
                        S_v  += c_vec[k] * T_b[n]  * ang;
                        St_v += c_vec[k] * dT_b[n] * ang;
                        Sp_v += c_vec[k] * T_b[n]  * dang;
                    }
                    double th  = tau * S_v;
                    double tht = S_v + tau * St_v;
                    double thp = tau * Sp_v;
                    double st  = sin(th), ct = cos(th);

                    double u_v[3]  = {st * er[0] + ct * ez[0], st * er[1] + ct * ez[1], st * er[2] + ct * ez[2]};
                    double ut_v[3] = {ct * er[0] - st * ez[0], ct * er[1] - st * ez[1], ct * er[2] - st * ez[2]};
                    double Pt[3]   = {rpv * u_v[0] + rv * tht * ut_v[0], rpv * u_v[1] + rv * tht * ut_v[1], rpv * u_v[2] + rv * tht * ut_v[2]};
                    double Pp[3]   = {rv * thp * ut_v[0] + rv * st * ep[0], rv * thp * ut_v[1] + rv * st * ep[1], rv * thp * ut_v[2] + rv * st * ep[2]};
                    double N_raw[3];
                    aim_v3_cross(Pt, Pp, N_raw);
                    double w2 = w_t * wpq;
                    P_out[3 * q + 0] = R_c[0] + rv * u_v[0];
                    P_out[3 * q + 1] = R_c[1] + rv * u_v[1];
                    P_out[3 * q + 2] = R_c[2] + rv * u_v[2];
                    N_out[3 * q + 0] = w2 * N_raw[0];
                    N_out[3 * q + 1] = w2 * N_raw[1];
                    N_out[3 * q + 2] = w2 * N_raw[2];
                    area_pass += w2 * sqrt(aim_v3_dot(N_raw, N_raw));
                }
            }
        }
        if (pass == 0) ias_area = area_pass;
    }

    double s_mirror = acos(fmax(-1.0, fmin(1.0, r0 / r_ball)));
    double s_bar = 0.0;
    if (mirror_exact) {
        s_bar = s_mirror;
    } else {
        for (int32_t k = 0; k < n_par; ++k) {
            if (modes[k].kind == 0) s_bar += c_vec[k];
        }
    }
    if (s_bar < 1e-5) s_bar = 1e-5;
    if (s_bar > AIM_PI - 1e-4) s_bar = AIM_PI - 1e-4;
    int32_t cap_np_min = (2 * mp + 2 < 6) ? 6 : (2 * mp + 2);
    if (cap_np_min > nq_p) cap_np_min = nq_p;
    int32_t q_cap = 0;
    for (int32_t it = 0; it < nq_int; ++it) {
        double t01 = 0.5 * (xtq[it] + 1.0);
        double w_t = 0.5 * wtq[it];
        double th_bar = s_bar + (AIM_PI - s_bar) * t01;
        int32_t rnp = 2 * (int32_t)ceil(0.5 * (double)nq_p * sin(th_bar));
        if (rnp < cap_np_min) rnp = cap_np_min;
        if (rnp > nq_p) rnp = nq_p;
        double wpq_cap = AIM_TWO_PI / (double)rnp;
        for (int32_t ip = 0; ip < rnp; ++ip, ++q_cap) {
            double phi = AIM_TWO_PI * ((double)ip + 0.5) / (double)rnp;
            double cp_v = cos(phi), sp_v = sin(phi);
            double s_phi = mirror_exact ? s_mirror : aim_ias_eval_s_rim(modes, c_vec, n_par, phi);
            double span = AIM_PI - s_phi;
            double th   = s_phi + span * t01;
            double st   = sin(th), ct = cos(th);
            double erx  = cp_v * ex[0] + sp_v * ey[0];
            double ery  = cp_v * ex[1] + sp_v * ey[1];
            double erz  = cp_v * ex[2] + sp_v * ey[2];
            double ux   = st * erx + ct * ez[0];
            double uy   = st * ery + ct * ez[1];
            double uz   = st * erz + ct * ez[2];
            double dS   = (w_t * span * wpq_cap) * (r_ball * r_ball * st);
            Pq_cap[3 * q_cap + 0] = R_c[0] + r_ball * ux;
            Pq_cap[3 * q_cap + 1] = R_c[1] + r_ball * uy;
            Pq_cap[3 * q_cap + 2] = R_c[2] + r_ball * uz;
            Nq_cap[3 * q_cap + 0] = dS * ux;
            Nq_cap[3 * q_cap + 1] = dS * uy;
            Nq_cap[3 * q_cap + 2] = dS * uz;
        }
    }

    geom_out->bcp_xyz[0]        = bcp[0];
    geom_out->bcp_xyz[1]        = bcp[1];
    geom_out->bcp_xyz[2]        = bcp[2];
    geom_out->bcp_rho           = cp.rho;
    geom_out->r0_bcp            = r0;
    geom_out->r_ball            = r_ball;
    geom_out->rms_zero_flux_cos = rms_cos;
    geom_out->ias_area          = ias_area;
    geom_out->n_iters           = n_iters;
    geom_out->mirror_exact      = mirror_exact;
    geom_out->nq_tot            = nq_tot;
    geom_out->nq_cap            = q_cap;
    geom_out->nq_exp            = nq_exp;
    geom_out->Pq_ias            = Pq_ias; Pq_ias = NULL;
    geom_out->Nq_ias            = Nq_ias; Nq_ias = NULL;
    geom_out->Pq_cap            = Pq_cap; Pq_cap = NULL;
    geom_out->Nq_cap            = Nq_cap; Nq_cap = NULL;
    geom_out->Pq_exp            = Pq_exp; Pq_exp = NULL;
    geom_out->Nq_exp            = Nq_exp; Nq_exp = NULL;

cleanup_outer:
    free(modes);
    free(c_vec);
    free(xtq);
    free(wtq);
    free(xte);
    free(wte);
    free(Pq_ias);
    free(Nq_ias);
    free(Pq_cap);
    free(Nq_cap);
    free(Pq_exp);
    free(Nq_exp);
    return status;
}

AIM_INTERNAL int32_t aim_ias_solve_patch_source(
    aim_ctx *ctx,
    const aim_density_source *source,
    int32_t atom_cup,
    int32_t atom_other,
    double r_ball_bohr,
    int32_t n_cheb,
    int32_t m_fourier,
    aim_ias_patch_geometry *geom_out)
{
    return aim_ias_solve_patch_impl(
        ctx, source, NULL, atom_cup, atom_other, r_ball_bohr, n_cheb, m_fourier, geom_out);
}

int32_t aim_ias_gauss_maxwell_zero_ode(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t atom_cup,
    int32_t atom_other,
    double r_ball_bohr,
    int32_t n_cheb,
    int32_t m_fourier,
    aim_zero_ode_ias_result *res_out)
{
    if (!wfn || !res_out || atom_cup < 0 || atom_cup >= wfn->n_atoms ||
        atom_other < 0 || atom_other >= wfn->n_atoms || atom_cup == atom_other) {
        return AIM_ERR_ARG;
    }
    memset(res_out, 0, sizeof(*res_out));

    aim_ias_patch_geometry geom;
    int32_t status = aim_ias_solve_patch_impl(
        ctx, NULL, wfn, atom_cup, atom_other, r_ball_bohr, n_cheb, m_fourier, &geom);
    if (status != AIM_OK) return status;

    const int32_t nq_tot = geom.nq_tot;
    const int32_t nq_cap = geom.nq_cap;
    const int32_t nq_alloc = (nq_tot >= nq_cap) ? nq_tot : nq_cap;
    double *Eq = (double *)calloc((size_t)(3 * nq_alloc), sizeof(double));
    double *Gq = (double *)calloc((size_t)(3 * nq_alloc), sizeof(double));
    double *Rq = (double *)calloc((size_t)nq_alloc, sizeof(double));
    if (!Eq || !Gq || !Rq) {
        free(Eq); free(Gq); free(Rq);
        aim_ias_patch_geometry_free(&geom);
        return AIM_ERR_NOMEM;
    }

    int32_t rc_fields = aim_eval_maxwell_fields_batch(
        ctx, wfn, (aim_int)nq_tot, geom.Pq_ias, -1, NULL, Eq, NULL, NULL, NULL);
    if (rc_fields == AIM_OK) {
        rc_fields = aim_eval_density_batch(
            ctx, wfn, (aim_int)nq_tot, geom.Pq_ias, 1, 0, Rq, Gq, NULL, NULL, NULL, NULL);
    }
    if (rc_fields != AIM_OK) {
        free(Eq); free(Gq); free(Rq);
        aim_ias_patch_geometry_free(&geom);
        return rc_fields;
    }

    double flux_ias = 0.0, grad_flux_ias = 0.0;
    for (int32_t q = 0; q < nq_tot; ++q) {
        flux_ias      += aim_v3_dot(&Eq[3 * q], &geom.Nq_ias[3 * q]);
        grad_flux_ias += aim_v3_dot(&Gq[3 * q], &geom.Nq_ias[3 * q]);
    }
    flux_ias /= AIM_POISSON_RHS_FACTOR;

    rc_fields = aim_eval_maxwell_fields_batch(
        ctx, wfn, (aim_int)nq_cap, geom.Pq_cap, -1, NULL, Eq, NULL, NULL, NULL);
    if (rc_fields == AIM_OK) {
        rc_fields = aim_eval_density_batch(
            ctx, wfn, (aim_int)nq_cap, geom.Pq_cap, 1, 0, Rq, Gq, NULL, NULL, NULL, NULL);
    }
    if (rc_fields != AIM_OK) {
        free(Eq); free(Gq); free(Rq);
        aim_ias_patch_geometry_free(&geom);
        return rc_fields;
    }

    double flux_cap = 0.0, grad_flux_cap = 0.0;
    for (int32_t q = 0; q < nq_cap; ++q) {
        flux_cap      += aim_v3_dot(&Eq[3 * q], &geom.Nq_cap[3 * q]);
        grad_flux_cap += aim_v3_dot(&Gq[3 * q], &geom.Nq_cap[3 * q]);
    }
    flux_cap /= AIM_POISSON_RHS_FACTOR;

    res_out->bcp_xyz[0]        = geom.bcp_xyz[0];
    res_out->bcp_xyz[1]        = geom.bcp_xyz[1];
    res_out->bcp_xyz[2]        = geom.bcp_xyz[2];
    res_out->bcp_rho           = geom.bcp_rho;
    res_out->r0_bcp            = geom.r0_bcp;
    res_out->r_ball            = geom.r_ball;
    res_out->rms_zero_flux_cos = geom.rms_zero_flux_cos;
    res_out->flux_ias          = flux_ias;
    res_out->flux_cap          = flux_cap;
    res_out->Q_net             = flux_ias + flux_cap;
    res_out->N_elec            = wfn->atomic_Z[atom_cup] - (flux_ias + flux_cap);
    res_out->L_defect_2d       = -0.25 * (grad_flux_ias + grad_flux_cap);
    res_out->ias_area          = geom.ias_area;
    res_out->n_iters           = geom.n_iters;
    res_out->mirror_exact      = geom.mirror_exact;

    free(Eq);
    free(Gq);
    free(Rq);
    aim_ias_patch_geometry_free(&geom);
    return AIM_OK;
}

int32_t aim_ias_gauss_maxwell_zero_ode_flat(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t atom_cup,
    int32_t atom_other,
    double r_ball_bohr,
    int32_t n_cheb,
    int32_t m_fourier,
    double *out_flat15)
{
    if (!out_flat15) return AIM_ERR_ARG;
    aim_zero_ode_ias_result res;
    int32_t rc = aim_ias_gauss_maxwell_zero_ode(
        ctx, wfn, atom_cup, atom_other, r_ball_bohr, n_cheb, m_fourier, &res);
    if (rc != AIM_OK) return rc;
    out_flat15[0]  = res.bcp_xyz[0];
    out_flat15[1]  = res.bcp_xyz[1];
    out_flat15[2]  = res.bcp_xyz[2];
    out_flat15[3]  = res.bcp_rho;
    out_flat15[4]  = res.r0_bcp;
    out_flat15[5]  = res.r_ball;
    out_flat15[6]  = res.rms_zero_flux_cos;
    out_flat15[7]  = res.flux_ias;
    out_flat15[8]  = res.flux_cap;
    out_flat15[9]  = res.Q_net;
    out_flat15[10] = res.N_elec;
    out_flat15[11] = res.L_defect_2d;
    out_flat15[12] = res.ias_area;
    out_flat15[13] = (double)res.n_iters;
    out_flat15[14] = (double)res.mirror_exact;
    return AIM_OK;
}

/* -------------------------------------------------------------------------
 * 2. aim_integrate_basins_zero_ode: compatibility name of aim_integrate_basins
 *
 * Despite the historical name this routine is NOT trajectory-free. The name and signature are kept for ABI
 * compatibility.
 * ------------------------------------------------------------------------- */

int32_t aim_integrate_basins_zero_ode(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t compute_bie,
    aim_atom_result *atoms_out,
    double *summary_out4)
{
    if (!wfn || !atoms_out) {
        return AIM_ERR_ARG;
    }
    return aim_integrate_basins(ctx, wfn, compute_bie, atoms_out, NULL, summary_out4);
}

int32_t aim_integrate_basins_zero_ode_flat(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t compute_bie,
    double *atoms_flat_out,
    double *summary_out4)
{
    if (!wfn || !atoms_flat_out) return AIM_ERR_ARG;
    aim_atom_result *ar = (aim_atom_result *)calloc((size_t)wfn->n_atoms, sizeof(aim_atom_result));
    if (!ar) return AIM_ERR_NOMEM;
    int32_t rc = aim_integrate_basins_zero_ode(ctx, wfn, compute_bie, ar, summary_out4);
    if (rc == AIM_OK || rc == AIM_ERR_CONVERGE) {
        for (int32_t a = 0; a < wfn->n_atoms; ++a) {
            double *row = atoms_flat_out + 14 * a;
            row[0]  = ar[a].N;
            row[1]  = ar[a].q;
            row[2]  = ar[a].dipole[0];
            row[3]  = ar[a].dipole[1];
            row[4]  = ar[a].dipole[2];
            row[5]  = ar[a].volume;
            row[6]  = ar[a].G;
            row[7]  = ar[a].K;
            row[8]  = ar[a].L;
            row[9]  = NAN; /* slot reserved; regional virial estimate quarantined to AIM_ENABLE_LEGACY_LITERATURE */
            row[10] = ar[a].V_BIE;
            row[11] = ar[a].E_BIE;
            row[12] = ar[a].dV_surf;
            row[13] = ar[a].lambda_loc;
        }
    }
    free(ar);
    return rc;
}
