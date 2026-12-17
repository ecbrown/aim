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
 *      V_IQA from a multi-center Becke grid assigned by steepest ascent.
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

static int32_t aim_topology_eval_rhs(
    const aim_density_source *src, double *scratch, const double xyz[3], int32_t direction_sign,
    double rho_out[1], double gradient[3], double derivative[3])
{
    double rho = NAN, g[3] = {NAN, NAN, NAN};
    int32_t rc = src->eval(src->user, xyz, 1, scratch, &rho, g, NULL);
    if (rc != AIM_OK) return rc < 0 ? rc : AIM_ERR_ARG;
    const double norm = hypot(hypot(g[0], g[1]), g[2]);
    if (!(rho > 0.0) || !isfinite(rho) || !(norm > 1e-14) || !isfinite(norm)) return AIM_ERR_CONVERGE;
    for (int32_t d = 0; d < 3; ++d) {
        if (!isfinite(g[d])) return AIM_ERR_RANGE;
        if (gradient) gradient[d] = g[d];
        derivative[d] = (double)direction_sign * g[d] / norm;
    }
    if (rho_out) rho_out[0] = rho;
    return AIM_OK;
}

static int32_t aim_topology_rhs_jacobian(
    const aim_density_source *src, double *scratch, const double xyz[3], int32_t direction_sign,
    double jacobian[3][3], double *norm_inf_out)
{
    double rho = NAN, g[3] = {NAN, NAN, NAN}, hess[9] = {0.0};
    int32_t rc = src->eval(src->user, xyz, 2, scratch, &rho, g, hess);
    if (rc != AIM_OK) return rc < 0 ? rc : AIM_ERR_ARG;
    const double norm = hypot(hypot(g[0], g[1]), g[2]);
    if (!(rho > 0.0) || !isfinite(rho) || !(norm > 1e-14) || !isfinite(norm)) return AIM_ERR_CONVERGE;
    double gth[3];
    for (int32_t col = 0; col < 3; ++col) {
        gth[col] = 0.0;
        for (int32_t row = 0; row < 3; ++row) gth[col] += g[row] * hess[3 * row + col];
    }
    double norm_inf = 0.0;
    for (int32_t row = 0; row < 3; ++row) {
        double row_sum = 0.0;
        for (int32_t col = 0; col < 3; ++col) {
            const double value = (double)direction_sign *
                                 (hess[3 * row + col] / norm - g[row] * gth[col] / (norm * norm * norm));
            if (!isfinite(value)) return AIM_ERR_RANGE;
            jacobian[row][col] = value;
            row_sum += fabs(value);
        }
        norm_inf = fmax(norm_inf, row_sum);
    }
    if (norm_inf_out) *norm_inf_out = norm_inf;
    return isfinite(norm_inf) ? AIM_OK : AIM_ERR_RANGE;
}

static int32_t aim_topology_tsit5_step(
    const aim_density_source *src, double *scratch, const double xyz[3], int32_t direction_sign,
    const double start_rhs[3], double h, double next[3], double error_vec[3])
{
    static const double A[6][6] = {
        {0.161},
        {-0.008480655492356989, 0.335480655492357},
        {2.8971530571054935, -6.359448489975075, 4.3622954328695815},
        {5.325864828439257, -11.748883564062828, 7.4955393428898365, -0.09249506636175525},
        {5.86145544294642, -12.92096931784711, 8.159367898576159, -0.071584973281401,
         -0.028269050394068383},
        {0.09646076681806523, 0.01, 0.4798896504144996, 1.379008574103742,
         -3.290069515436081, 2.324710524099774}
    };
    static const double btilde[7] = {
        -0.0017800110522257714, -0.0008164344596567469, 0.007880878010261995,
        -0.1447110071732629, 0.5823571654525552, -0.45808210592918697, 1.0 / 66.0
    };
    double k[7][3], stage[3];
    memcpy(k[0], start_rhs, sizeof(k[0]));
    for (int32_t i = 1; i <= 6; ++i) {
        for (int32_t d = 0; d < 3; ++d) {
            double sum = 0.0;
            for (int32_t j = 0; j < i; ++j) sum += A[i - 1][j] * k[j][d];
            stage[d] = xyz[d] + h * sum;
        }
        int32_t rc = aim_topology_eval_rhs(src, scratch, stage, direction_sign, NULL, NULL, k[i]);
        if (rc != AIM_OK) return rc;
    }
    memcpy(next, stage, sizeof(stage));
    for (int32_t d = 0; d < 3; ++d) {
        double e = 0.0;
        for (int32_t i = 0; i < 7; ++i) e += btilde[i] * k[i][d];
        error_vec[d] = h * e;
    }
    return AIM_OK;
}

static int aim_topology_lu3_factor(double a[3][3], int32_t piv[3])
{
    return aim_dgetrf(3, &a[0][0], piv, NULL) == AIM_OK;
}

static int aim_topology_lu3_solve(double a[3][3], const int32_t piv[3],
                                 const double rhs[3], double x[3])
{
    if (aim_dgetrs(3, 1, &a[0][0], piv, rhs, x) != AIM_OK) return 0;
    return isfinite(x[0]) && isfinite(x[1]) && isfinite(x[2]);
}

static int32_t aim_topology_rodas5p_step(
    const aim_density_source *src, double *scratch, const double xyz[3], int32_t direction_sign,
    const double start_rhs[3], double jacobian[3][3], double h,
    double next[3], double error_vec[3])
{
    static const double gamma = 0.21193756319429014;
    static const double A[8][8] = {
        {0.0},
        {3.0},
        {2.849394379747939, 0.45842242204463923},
        {-6.954028509809101, 2.489845061869568, -10.358996098473584},
        {2.8029986275628964, 0.5072464736228206, -0.3988312541770524, -0.04721187230404641},
        {-7.502846399306121, 2.561846144803919, -11.627539656261098, -0.18268767659942256,
         0.030198172008377946},
        {-7.502846399306121, 2.561846144803919, -11.627539656261098, -0.18268767659942256,
         0.030198172008377946, 1.0},
        {-7.502846399306121, 2.561846144803919, -11.627539656261098, -0.18268767659942256,
         0.030198172008377946, 1.0, 1.0}
    };
    static const double C[8][8] = {
        {0.0},
        {-14.155112264123755},
        {-17.97296035885952, -2.859693295451294},
        {147.12150275711716, -1.41221402718213, 71.68940251302358},
        {165.43517024871676, -0.4592823456491126, 42.90938336958603, -5.961986721573306},
        {24.854864614690072, -3.0009227002832186, 47.4931110020768, 5.5814197821558125,
         -0.6610691825249471},
        {30.91273214028599, -3.1208243349937974, 77.79954646070892, 34.28646028294783,
         -19.097331116725623, -28.087943162872662},
        {37.80277123390563, -3.2571969029072276, 112.26918849496327, 66.9347231244047,
         -40.06618937091002, -54.66780262877968, -9.48861652309627}
    };
    double lu[3][3], k[8][3], stage[3], rhs[3];
    int32_t piv[3];
    for (int32_t r = 0; r < 3; ++r) {
        for (int32_t c = 0; c < 3; ++c) lu[r][c] = (r == c ? 1.0 : 0.0) - gamma * h * jacobian[r][c];
    }
    if (!aim_topology_lu3_factor(lu, piv)) return AIM_ERR_CONVERGE;
    for (int32_t d = 0; d < 3; ++d) rhs[d] = gamma * h * start_rhs[d];
    if (!aim_topology_lu3_solve(lu, piv, rhs, k[0])) return AIM_ERR_CONVERGE;
    for (int32_t i = 1; i < 8; ++i) {
        for (int32_t d = 0; d < 3; ++d) {
            double sum = 0.0;
            for (int32_t j = 0; j < i; ++j) sum += A[i][j] * k[j][d];
            stage[d] = xyz[d] + sum;
        }
        double deriv[3];
        int32_t rc = aim_topology_eval_rhs(src, scratch, stage, direction_sign, NULL, NULL, deriv);
        if (rc != AIM_OK) return rc;
        for (int32_t d = 0; d < 3; ++d) {
            double sum = gamma * h * deriv[d];
            for (int32_t j = 0; j < i; ++j) sum += gamma * C[i][j] * k[j][d];
            rhs[d] = sum;
        }
        if (!aim_topology_lu3_solve(lu, piv, rhs, k[i])) return AIM_ERR_CONVERGE;
    }
    for (int32_t d = 0; d < 3; ++d) {
        double sum = k[7][d];
        for (int32_t i = 0; i < 7; ++i) sum += A[7][i] * k[i][d];
        next[d] = xyz[d] + sum;
        error_vec[d] = k[7][d];
        if (!isfinite(next[d]) || !isfinite(error_vec[d])) return AIM_ERR_CONVERGE;
    }
    return AIM_OK;
}

static double aim_topology_error_norm(const double xyz[3], const double next[3],
                                      const double error_vec[3], double h)
{
    double sum2 = 0.0;
    for (int32_t d = 0; d < 3; ++d) {
        const double scale = 1e-10 + 1e-6 * fmax(h, fabs(next[d] - xyz[d]));
        const double e = error_vec[d] / scale;
        sum2 += e * e;
    }
    return sqrt(sum2 / 3.0);
}

int32_t aim_topology_flow_advance(
    const aim_density_source *src, double *scratch, const double xyz[3], int32_t direction_sign,
    double max_step, double *step_size_io, int32_t *explicit_rejections_io,
    double xyz_next[3], double *accepted_step_out)
{
    if (!src || !src->eval || !scratch || !xyz || !xyz_next || !step_size_io ||
        direction_sign == 0 || !(max_step > 0.0) || !isfinite(max_step) ||
        !isfinite(*step_size_io)) return AIM_ERR_ARG;
    if (accepted_step_out) *accepted_step_out = 0.0;
    double h = *step_size_io > 0.0 ? fmin(*step_size_io, max_step) : max_step;
    int32_t explicit_rejections = explicit_rejections_io ? *explicit_rejections_io : 0;
    double start_rhs[3];
    int32_t rc = aim_topology_eval_rhs(src, scratch, xyz, direction_sign, NULL, NULL, start_rhs);
    if (rc != AIM_OK) return rc;

    for (int32_t attempt = 0; attempt < 40; ++attempt) {
        double fine[3], err[3];
        rc = aim_topology_tsit5_step(src, scratch, xyz, direction_sign, start_rhs, h, fine, err);
        if (rc != AIM_OK) return rc;
        double error = aim_topology_error_norm(xyz, fine, err, h);
        if (!isfinite(error)) error = INFINITY;
        if (error <= 1.0) {
            memcpy(xyz_next, fine, sizeof(fine));
            const double factor = error > 1e-14 ? 0.9 * pow(error, -0.2) : 2.0;
            *step_size_io = fmin(max_step, h * fmax(0.2, fmin(2.0, factor)));
            if (explicit_rejections_io) *explicit_rejections_io = 0;
            if (accepted_step_out) *accepted_step_out = h;
            return AIM_OK;
        }

        if (explicit_rejections < INT32_MAX) ++explicit_rejections;
        if (explicit_rejections >= 4) {
            double jacobian[3][3], jacobian_norm = 0.0;
            rc = aim_topology_rhs_jacobian(src, scratch, xyz, direction_sign, jacobian, &jacobian_norm);
            if (rc != AIM_OK) return rc;
            if (h * jacobian_norm >= 3.0) {
                rc = aim_topology_rodas5p_step(src, scratch, xyz, direction_sign, start_rhs,
                                               jacobian, h, fine, err);
                if (rc == AIM_OK) {
                    error = aim_topology_error_norm(xyz, fine, err, h);
                    if (isfinite(error) && error <= 1.0) {
                        memcpy(xyz_next, fine, sizeof(fine));
                        const double factor = error > 1e-14 ? 0.9 * pow(error, -0.2) : 2.0;
                        *step_size_io = fmin(max_step, h * fmax(0.2, fmin(2.0, factor)));
                        if (explicit_rejections_io) *explicit_rejections_io = 0;
                        if (accepted_step_out) *accepted_step_out = h;
                        return AIM_OK;
                    }
                } else if (rc != AIM_ERR_CONVERGE) {
                    return rc;
                }
            }
        }

        double factor = isfinite(error) && error > 0.0 ? 0.9 * pow(error, -0.2) : 0.2;
        factor = fmax(0.1, fmin(0.5, factor));
        h *= factor;
        if (!(h > fmax(1e-12, max_step * 1e-9))) {
            if (explicit_rejections_io) *explicit_rejections_io = explicit_rejections;
            return AIM_ERR_CONVERGE;
        }
    }
    if (explicit_rejections_io) *explicit_rejections_io = explicit_rejections;
    return AIM_ERR_CONVERGE;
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

static int32_t aim_ias_trace_bond_path_source(
    const aim_density_source *src,
    const double *bcp_xyz,
    int32_t direction_sign,
    double step_bohr,
    int32_t max_steps,
    int32_t *termi_atom_out)
{
    if (!src || !src->eval || !src->center_xyz || src->n_centers < 2 || !bcp_xyz ||
        max_steps < 2 || step_bohr <= 0.0 || !termi_atom_out) {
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
        double rho_c = 0.0, g[3] = {0.0};
        if (src->eval(src->user, cur_a, 1, scratch, &rho_c, g, NULL) == AIM_OK) {
            double h = (0.25 * leash < 0.015 * u) ? (0.25 * leash) : 0.015 * u;
            for (int it = 0; it < 120; ++it) {
                double gn = sqrt(aim_v3_dot(g, g));
                if (gn < 1e-12 || h < 1e-6 * u) break;
                double cand[3] = {
                    cur_a[0] + h * (g[0] / gn),
                    cur_a[1] + h * (g[1] / gn),
                    cur_a[2] + h * (g[2] / gn)
                };
                double d2 = (cand[0] - nuc[0]) * (cand[0] - nuc[0]) +
                            (cand[1] - nuc[1]) * (cand[1] - nuc[1]) +
                            (cand[2] - nuc[2]) * (cand[2] - nuc[2]);
                if (d2 > leash * leash) {
                    h *= 0.5;
                    continue;
                }
                double rc = 0.0, gc[3] = {0.0};
                if (src->eval(src->user, cand, 1, scratch, &rc, gc, NULL) == AIM_OK && rc > rho_c) {
                    cur_a[0] = cand[0]; cur_a[1] = cand[1]; cur_a[2] = cand[2];
                    rho_c = rc;
                    g[0] = gc[0]; g[1] = gc[1]; g[2] = gc[2];
                } else {
                    h *= 0.5;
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
        bcp_xyz[0] + sgn * step_bohr * vx,
        bcp_xyz[1] + sgn * step_bohr * vy,
        bcp_xyz[2] + sgn * step_bohr * vz
    };
    int32_t term_atom = -1;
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
        if (best_d < 1.5 * step_bohr) {
            term_atom = best_a;
            break;
        }
        double rho_tmp = 0.0, g1[3] = {0.0}, g2[3] = {0.0};
        if (src->eval(src->user, cur, 1, scratch, &rho_tmp, g1, NULL) != AIM_OK) break;
        double gn1 = sqrt(aim_v3_dot(g1, g1));
        if (gn1 < 1e-12) break;
        double mid[3] = {
            cur[0] + 0.5 * step_bohr * (g1[0] / gn1),
            cur[1] + 0.5 * step_bohr * (g1[1] / gn1),
            cur[2] + 0.5 * step_bohr * (g1[2] / gn1)
        };
        if (src->eval(src->user, mid, 1, scratch, &rho_tmp, g2, NULL) != AIM_OK) break;
        double gn2 = sqrt(aim_v3_dot(g2, g2));
        if (gn2 < 1e-12) break;
        cur[0] += step_bohr * (g2[0] / gn2);
        cur[1] += step_bohr * (g2[1] / gn2);
        cur[2] += step_bohr * (g2[2] / gn2);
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

        double w_q = pow(rho_q, 0.15);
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
            double dw_dth = 0.15 * pow(rho_q, -0.85) * aim_v3_dot(g_q, r_ut);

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
    memset(geom, 0, sizeof(*geom));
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
        const double step = aim_ctx_param_is_set_key(ctx, "cp.path_step")
            ? aim_ctx_param_f64_or(ctx, "cp.path_step", 0.02) : 0.02;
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
    double uref[3] = {fabs(ez[0]) < 0.9 ? 1.0 : 0.0, fabs(ez[0]) < 0.9 ? 0.0 : 1.0, 0.0};
    double ey[3], ex[3];
    aim_v3_cross(ez, uref, ey);
    double eyn = sqrt(aim_v3_dot(ey, ey));
    ey[0] /= eyn; ey[1] /= eyn; ey[2] /= eyn;
    aim_v3_cross(ey, ez, ex);
    double exn = sqrt(aim_v3_dot(ex, ex));
    ex[0] /= exn; ex[1] /= exn; ex[2] /= exn;

    /* 2. 1.7.1: the closed-form mirror disk of symmetric diatomics is not taken, because the mirror symmetry of the
     *    density is not proven (up to 1.7.0 two sample points decided it); the surface is always found by the
     *    collocation below, and mirror_exact is 0 */
    const int32_t mirror_exact = 0;

    int32_t nq_t = (int32_t)aim_ctx_param_i64_or(ctx, "ias.n_polar", 24);
    int32_t nq_p = (int32_t)aim_ctx_param_i64_or(ctx, "ias.n_azimuth", 32);
    if (nq_t < 4) nq_t = 4;
    if (nq_t > 512) nq_t = 512;
    if (nq_p < 4) nq_p = 4;
    if (nq_p > 1024) nq_p = 1024;
    const int32_t nq_tot = nq_t * nq_p;

    int32_t n_par = nt * (1 + 2 * mp);
    aim_ias_mode *modes = (aim_ias_mode *)calloc((size_t)n_par, sizeof(aim_ias_mode));
    double *c_vec  = (double *)calloc((size_t)n_par, sizeof(double));
    double *xtq    = (double *)calloc((size_t)nq_t, sizeof(double));
    double *wtq    = (double *)calloc((size_t)nq_t, sizeof(double));
    double *Pq_ias = (double *)calloc((size_t)(3 * nq_tot), sizeof(double));
    double *Nq_ias = (double *)calloc((size_t)(3 * nq_tot), sizeof(double));
    double *Pq_cap = (double *)calloc((size_t)(3 * nq_tot), sizeof(double));
    double *Nq_cap = (double *)calloc((size_t)(3 * nq_tot), sizeof(double));
    double *S_rim  = (double *)calloc((size_t)nq_p, sizeof(double));

    int32_t status = AIM_OK;
    if (!modes || !c_vec || !xtq || !wtq || !Pq_ias || !Nq_ias || !Pq_cap || !Nq_cap || !S_rim) {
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
        int32_t nt_c = nt + 6;
        int32_t np_c = (2 * mp + 6 < 12) ? 12 : (2 * mp + 6);
        int32_t n_col = nt_c * np_c;
        int32_t n_rows = n_col + n_par;

        aim_ias_col_ws ws;
        memset(&ws, 0, sizeof(ws));
        ws.n_col = n_col;
        ws.n_par = n_par;
        ws.R_c[0] = R_c[0]; ws.R_c[1] = R_c[1]; ws.R_c[2] = R_c[2];
        ws.ez[0]  = ez[0];  ws.ez[1]  = ez[1];  ws.ez[2]  = ez[2];

        double *xtc   = (double *)calloc((size_t)nt_c, sizeof(double));
        double *wtc   = (double *)calloc((size_t)nt_c, sizeof(double));
        ws.r_c        = (double *)calloc((size_t)n_col, sizeof(double));
        ws.rp_c       = (double *)calloc((size_t)n_col, sizeof(double));
        ws.erho_c     = (double *)calloc((size_t)(3 * n_col), sizeof(double));
        ws.ephi_c     = (double *)calloc((size_t)(3 * n_col), sizeof(double));
        ws.B_th       = (double *)calloc((size_t)n_col * (size_t)n_par, sizeof(double));
        ws.B_tht      = (double *)calloc((size_t)n_col * (size_t)n_par, sizeof(double));
        ws.B_thp      = (double *)calloc((size_t)n_col * (size_t)n_par, sizeof(double));
        ws.reg_w      = (double *)calloc((size_t)n_par, sizeof(double));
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

        if (!xtc || !wtc || !ws.r_c || !ws.rp_c || !ws.erho_c || !ws.ephi_c ||
            !ws.B_th || !ws.B_tht || !ws.B_thp || !ws.reg_w || !ws.P_buf ||
            !ws.rho_buf || !ws.grd_buf || !ws.hes_buf || !f_vec || !f_try ||
            !J_mat || !A_spd || !rhs || !dc || !c_try) {
            free(xtc); free(wtc); free(ws.r_c); free(ws.rp_c); free(ws.erho_c); free(ws.ephi_c);
            free(ws.B_th); free(ws.B_tht); free(ws.B_thp); free(ws.reg_w); free(ws.P_buf);
            free(ws.rho_buf); free(ws.grd_buf); free(ws.hes_buf); free(f_vec); free(f_try);
            free(J_mat); free(A_spd); free(rhs); free(dc); free(c_try);
            status = AIM_ERR_NOMEM;
            goto cleanup_outer;
        }

        aim_gauss_legendre(nt_c, xtc, wtc);
        double log_rat = log(r_ball / r0);
        for (int32_t k = 0; k < n_par; ++k) {
            double nn = (double)modes[k].n;
            double mm = (double)modes[k].m;
            ws.reg_w[k] = 1e-6 * (nn * nn + mm * mm);
        }

        double T_b[64], dT_b[64];
        for (int32_t it = 0; it < nt_c; ++it) {
            double tau = 0.5 * (xtc[it] + 1.0);
            double rv  = r0 * exp(log_rat * tau * tau);
            double rpv = rv * (2.0 * log_rat * tau);
            aim_cheb_tau(nt, tau, T_b, dT_b);

            for (int32_t ip = 0; ip < np_c; ++ip) {
                int32_t q = it * np_c + ip;
                double phi = AIM_TWO_PI * ((double)ip + 0.5) / (double)np_c;
                double cp_v = cos(phi), sp_v = sin(phi);
                ws.r_c[q]  = rv;
                ws.rp_c[q] = rpv;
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

        free(xtc); free(wtc); free(ws.r_c); free(ws.rp_c); free(ws.erho_c); free(ws.ephi_c);
        free(ws.B_th); free(ws.B_tht); free(ws.B_thp); free(ws.reg_w); free(ws.P_buf);
        free(ws.rho_buf); free(ws.grd_buf); free(ws.hes_buf); free(f_vec); free(f_try);
        free(J_mat); free(A_spd); free(rhs); free(dc); free(c_try);
        if (status != AIM_OK) goto cleanup_outer;
    }

    /* 4. 2D Surface Quadrature on IAS Patch + Exact S_{R_ball} Spherical Cap */
    aim_gauss_legendre(nq_t, xtq, wtq);
    double wpq = AIM_TWO_PI / (double)nq_p;
    double log_rat = log(r_ball / r0);
    double ias_area = 0.0;

    for (int32_t ip = 0; ip < nq_p; ++ip) {
        double phi = AIM_TWO_PI * ((double)ip + 0.5) / (double)nq_p;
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
        S_rim[ip] = s_val;
    }

    {
        double T_b[64], dT_b[64];
        for (int32_t it = 0; it < nq_t; ++it) {
            double tau = 0.5 * (xtq[it] + 1.0);
            double w_t = 0.5 * wtq[it];
            double rv  = r0 * exp(log_rat * tau * tau);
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
                Pq_ias[3 * q + 0] = R_c[0] + rv * u_v[0];
                Pq_ias[3 * q + 1] = R_c[1] + rv * u_v[1];
                Pq_ias[3 * q + 2] = R_c[2] + rv * u_v[2];
                Nq_ias[3 * q + 0] = w2 * N_raw[0];
                Nq_ias[3 * q + 1] = w2 * N_raw[1];
                Nq_ias[3 * q + 2] = w2 * N_raw[2];
                ias_area += w2 * sqrt(aim_v3_dot(N_raw, N_raw));
            }
        }
    }

    for (int32_t it = 0; it < nq_t; ++it) {
        double t01 = 0.5 * (xtq[it] + 1.0);
        double w_t = 0.5 * wtq[it];
        for (int32_t ip = 0; ip < nq_p; ++ip) {
            int32_t q = it * nq_p + ip;
            double phi = AIM_TWO_PI * ((double)ip + 0.5) / (double)nq_p;
            double cp_v = cos(phi), sp_v = sin(phi);
            double span = AIM_PI - S_rim[ip];
            double th   = S_rim[ip] + span * t01;
            double st   = sin(th), ct = cos(th);
            double erx  = cp_v * ex[0] + sp_v * ey[0];
            double ery  = cp_v * ex[1] + sp_v * ey[1];
            double erz  = cp_v * ex[2] + sp_v * ey[2];
            double ux   = st * erx + ct * ez[0];
            double uy   = st * ery + ct * ez[1];
            double uz   = st * erz + ct * ez[2];
            double dS   = (w_t * span * wpq) * (r_ball * r_ball * st);
            Pq_cap[3 * q + 0] = R_c[0] + r_ball * ux;
            Pq_cap[3 * q + 1] = R_c[1] + r_ball * uy;
            Pq_cap[3 * q + 2] = R_c[2] + r_ball * uz;
            Nq_cap[3 * q + 0] = dS * ux;
            Nq_cap[3 * q + 1] = dS * uy;
            Nq_cap[3 * q + 2] = dS * uz;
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
    geom_out->Pq_ias            = Pq_ias; Pq_ias = NULL;
    geom_out->Nq_ias            = Nq_ias; Nq_ias = NULL;
    geom_out->Pq_cap            = Pq_cap; Pq_cap = NULL;
    geom_out->Nq_cap            = Nq_cap; Nq_cap = NULL;

cleanup_outer:
    free(modes);
    free(c_vec);
    free(xtq);
    free(wtq);
    free(Pq_ias);
    free(Nq_ias);
    free(Pq_cap);
    free(Nq_cap);
    free(S_rim);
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
    double *Eq = (double *)calloc((size_t)(3 * nq_tot), sizeof(double));
    double *Gq = (double *)calloc((size_t)(3 * nq_tot), sizeof(double));
    double *Rq = (double *)calloc((size_t)nq_tot, sizeof(double));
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
        ctx, wfn, (aim_int)nq_tot, geom.Pq_cap, -1, NULL, Eq, NULL, NULL, NULL);
    if (rc_fields == AIM_OK) {
        rc_fields = aim_eval_density_batch(
            ctx, wfn, (aim_int)nq_tot, geom.Pq_cap, 1, 0, Rq, Gq, NULL, NULL, NULL, NULL);
    }
    if (rc_fields != AIM_OK) {
        free(Eq); free(Gq); free(Rq);
        aim_ias_patch_geometry_free(&geom);
        return rc_fields;
    }

    double flux_cap = 0.0, grad_flux_cap = 0.0;
    for (int32_t q = 0; q < nq_tot; ++q) {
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
    int32_t n_theta,
    int32_t n_phi,
    int32_t n_rad,
    int32_t compute_iqa,
    aim_atom_result *atoms_out,
    double *summary_out4)
{
    if (!wfn || !atoms_out || n_theta < 2 || n_phi < 4 || n_rad < 4) {
        return AIM_ERR_ARG;
    }
    return aim_integrate_basins(ctx, wfn, n_theta, n_phi, n_rad, compute_iqa, atoms_out, NULL, summary_out4);
}

int32_t aim_integrate_basins_zero_ode_flat(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t n_theta,
    int32_t n_phi,
    int32_t n_rad,
    int32_t compute_iqa,
    double *atoms_flat_out,
    double *summary_out4)
{
    if (!wfn || !atoms_flat_out) return AIM_ERR_ARG;
    aim_atom_result *ar = (aim_atom_result *)calloc((size_t)wfn->n_atoms, sizeof(aim_atom_result));
    if (!ar) return AIM_ERR_NOMEM;
    int32_t rc = aim_integrate_basins_zero_ode(ctx, wfn, n_theta, n_phi, n_rad, compute_iqa, ar, summary_out4);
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
            row[10] = ar[a].V_IQA;
            row[11] = ar[a].E_IQA;
            row[12] = ar[a].dV_surf;
            row[13] = ar[a].lambda_loc;
        }
    }
    free(ar);
    return rc;
}
