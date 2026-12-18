/*
 * aim_ode.c — Mandatory Centralized Tsit5(4) & Rodas5P Adaptive ODE Engine
 *
 * Sole definition of explicit Tsitouras 5(4) (FSAL) and stiffly-accurate
 * L-stable Rodas5P 5(4) tableaus for the entire library (ISO C17, stack-only,
 * zero VLAs, zero per-step heap allocations).
 *
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"

/* Tsitouras 5(4) FSAL 7-stage explicit Butcher tableau */
static const double aim_ode_tsit_a[6][6] = {
    {0.161},
    {-0.008480655492356989, 0.335480655492357},
    {2.8971530571054935, -6.359448489975075, 4.3622954328695815},
    {5.325864828439257, -11.748883564062828, 7.4955393428898365, -0.09249506636175525},
    {5.86145544294642, -12.92096931784711, 8.159367898576159, -0.071584973281401, -0.028269050394068383},
    {0.09646076681806523, 0.01, 0.4798896504144996, 1.379008574103742,
     -3.290069515436081, 2.324710524099774}
};

static const double aim_ode_tsit_btilde[7] = {
    -0.0017800110522257714, -0.0008164344596567469, 0.007880878010261995,
    -0.1447110071732629, 0.5823571654525552, -0.45808210592918697,
    1.0 / 66.0
};

/* Rodas5P 5(4) 8-stage L-stable stiffly accurate Rosenbrock-Wanner method */
static const double aim_ode_rodas_gamma = 0.21193756319429014;

static const double aim_ode_rodas_A[8][8] = {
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

static const double aim_ode_rodas_C[8][8] = {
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

/* -------------------------------------------------------------------------- *
 * 3D Unit-Speed Gradient-Flow Engine                                         *
 * -------------------------------------------------------------------------- */

int32_t aim_ode3_unit_jacobian(
    const double g[3], const double hess[9], int32_t direction_sign, double grad_floor,
    double jac_out[3][3], double *norm_inf_out)
{
    if (!g || !hess || !jac_out || direction_sign == 0) return AIM_ERR_ARG;
    const double gn = hypot(hypot(g[0], g[1]), g[2]);
    const double gfloor = (grad_floor > 0.0) ? grad_floor : 1e-13;
    if (!(gn > gfloor) || !isfinite(gn)) return AIM_ERR_CONVERGE;
    const double inv_gn = 1.0 / gn;
    const double sgn = (direction_sign >= 0) ? 1.0 : -1.0;
    const double u_raw[3] = {g[0] * inv_gn, g[1] * inv_gn, g[2] * inv_gn};
    double norm_inf = 0.0;
    for (int32_t row = 0; row < 3; ++row) {
        double row_sum = 0.0;
        for (int32_t col = 0; col < 3; ++col) {
            const double u_dot_h =
                u_raw[0] * hess[col] + u_raw[1] * hess[3 + col] + u_raw[2] * hess[6 + col];
            const double val = sgn * (hess[3 * row + col] - u_raw[row] * u_dot_h) * inv_gn;
            if (!isfinite(val)) return AIM_ERR_CONVERGE;
            jac_out[row][col] = val;
            row_sum += fabs(val);
        }
        norm_inf = fmax(norm_inf, row_sum);
    }
    if (!isfinite(norm_inf)) return AIM_ERR_CONVERGE;
    if (norm_inf_out) *norm_inf_out = norm_inf;
    return AIM_OK;
}

int32_t aim_ode3_eval_unit(
    const aim_ode3_problem *prob, const double xyz[3], double u_out[3],
    double *val_out, double grad_out[3], double *gn_out, int32_t *evals_io)
{
    if (!prob || !prob->eval_jet || !xyz || !u_out || prob->direction_sign == 0) return AIM_ERR_ARG;
    double val = NAN, g[3] = {NAN, NAN, NAN};
    const int32_t rc = prob->eval_jet(prob->user, xyz, 1, &val, g, NULL);
    if (evals_io) ++(*evals_io);
    if (rc != AIM_OK) return rc;
    const double gn = hypot(hypot(g[0], g[1]), g[2]);
    const double gfloor = (prob->grad_floor > 0.0) ? prob->grad_floor : 1e-13;
    if (!isfinite(val) || !isfinite(gn) || !(gn > gfloor) ||
        !isfinite(g[0]) || !isfinite(g[1]) || !isfinite(g[2])) {
        return AIM_ERR_CONVERGE;
    }
    const double sgn = (prob->direction_sign >= 0) ? 1.0 : -1.0;
    const double inv_gn = sgn / gn;
    u_out[0] = g[0] * inv_gn;
    u_out[1] = g[1] * inv_gn;
    u_out[2] = g[2] * inv_gn;
    if (val_out) *val_out = val;
    if (grad_out) { grad_out[0] = g[0]; grad_out[1] = g[1]; grad_out[2] = g[2]; }
    if (gn_out) *gn_out = gn;
    return AIM_OK;
}

static int32_t aim_ode3_eval_jacobian(
    const aim_ode3_problem *prob, const double xyz[3], double jac_out[3][3],
    double *norm_inf_out, int32_t *evals_io)
{
    double val = NAN, g[3] = {NAN, NAN, NAN}, hess[9];
    const int32_t rc = prob->eval_jet(prob->user, xyz, 2, &val, g, hess);
    if (evals_io) ++(*evals_io);
    if (rc != AIM_OK) return rc;
    if (!isfinite(val)) return AIM_ERR_CONVERGE;
    for (int32_t i = 0; i < 9; ++i) {
        if (!isfinite(hess[i])) return AIM_ERR_CONVERGE;
    }
    return aim_ode3_unit_jacobian(g, hess, prob->direction_sign, prob->grad_floor, jac_out, norm_inf_out);
}

static int32_t aim_ode3_tsit5_step(
    const aim_ode3_problem *prob, const double x_guard[3], const double x[3], const double u0[3],
    double h, double fine[3], double err_vec[3], double end_u[3],
    double *end_val_out, double end_g_out[3], double *end_gn_out, int32_t *evals_io)
{
    double k[7][3], stage[3];
    k[0][0] = u0[0]; k[0][1] = u0[1]; k[0][2] = u0[2];
    for (int32_t i = 1; i <= 6; ++i) {
        for (int32_t d = 0; d < 3; ++d) {
            double sum = 0.0;
            for (int32_t l = 0; l < i; ++l) sum += aim_ode_tsit_a[i - 1][l] * k[l][d];
            stage[d] = x[d] + h * sum;
            if (!isfinite(stage[d])) return AIM_ERR_CONVERGE;
        }
        if (prob->stage_guard && !prob->stage_guard(prob->user, x_guard, stage)) {
            return AIM_ERR_CONVERGE;
        }
        const int32_t last = (i == 6);
        const int32_t rc = aim_ode3_eval_unit(
            prob, stage, k[i], last ? end_val_out : NULL,
            last ? end_g_out : NULL, last ? end_gn_out : NULL, evals_io);
        if (rc != AIM_OK) return rc;
    }
    for (int32_t d = 0; d < 3; ++d) {
        double err = 0.0;
        for (int32_t i = 0; i < 7; ++i) err += aim_ode_tsit_btilde[i] * k[i][d];
        fine[d] = stage[d];
        err_vec[d] = h * err;
        end_u[d] = k[6][d];
        if (!isfinite(err_vec[d])) return AIM_ERR_CONVERGE;
    }
    return AIM_OK;
}

static int32_t aim_ode3_rodas5p_step(
    const aim_ode3_problem *prob, const double x_guard[3], const double x[3], const double u0[3],
    double jac[3][3], double h, double fine[3], double err_vec[3], double end_u[3],
    double *end_val_out, double end_g_out[3], double *end_gn_out, int32_t *evals_io)
{
    double lu[3][3];
    int32_t piv[3];
    double k[8][3], stage[3], deriv[3], rhs[3];
    for (int32_t row = 0; row < 3; ++row) {
        for (int32_t col = 0; col < 3; ++col) {
            lu[row][col] = (row == col ? 1.0 : 0.0) - aim_ode_rodas_gamma * h * jac[row][col];
        }
    }
    if (aim_dgetrf(3, &lu[0][0], piv, NULL) != AIM_OK) return AIM_ERR_CONVERGE;
    for (int32_t d = 0; d < 3; ++d) rhs[d] = aim_ode_rodas_gamma * h * u0[d];
    if (aim_dgetrs(3, 1, &lu[0][0], piv, rhs, k[0]) != AIM_OK) return AIM_ERR_CONVERGE;
    for (int32_t d = 0; d < 3; ++d) {
        if (!isfinite(k[0][d])) return AIM_ERR_CONVERGE;
    }

    for (int32_t i = 1; i < 8; ++i) {
        for (int32_t d = 0; d < 3; ++d) {
            double sum = 0.0;
            for (int32_t l = 0; l < i; ++l) sum += aim_ode_rodas_A[i][l] * k[l][d];
            stage[d] = x[d] + sum;
            if (!isfinite(stage[d])) return AIM_ERR_CONVERGE;
        }
        if (prob->stage_guard && !prob->stage_guard(prob->user, x_guard, stage)) {
            return AIM_ERR_CONVERGE;
        }
        const int32_t rc = aim_ode3_eval_unit(prob, stage, deriv, NULL, NULL, NULL, evals_io);
        if (rc != AIM_OK) return rc;
        for (int32_t d = 0; d < 3; ++d) {
            double sum = aim_ode_rodas_gamma * h * deriv[d];
            for (int32_t l = 0; l < i; ++l) sum += aim_ode_rodas_gamma * aim_ode_rodas_C[i][l] * k[l][d];
            rhs[d] = sum;
        }
        if (aim_dgetrs(3, 1, &lu[0][0], piv, rhs, k[i]) != AIM_OK) return AIM_ERR_CONVERGE;
        for (int32_t d = 0; d < 3; ++d) {
            if (!isfinite(k[i][d])) return AIM_ERR_CONVERGE;
        }
    }

    for (int32_t d = 0; d < 3; ++d) {
        double sum = k[7][d];
        for (int32_t i = 0; i < 7; ++i) sum += aim_ode_rodas_A[7][i] * k[i][d];
        fine[d] = x[d] + sum;
        err_vec[d] = k[7][d];
        if (!isfinite(fine[d]) || !isfinite(err_vec[d])) return AIM_ERR_CONVERGE;
    }
    if (prob->stage_guard && !prob->stage_guard(prob->user, x_guard, fine)) {
        return AIM_ERR_CONVERGE;
    }
    return aim_ode3_eval_unit(prob, fine, end_u, end_val_out, end_g_out, end_gn_out, evals_io);
}

static double aim_ode3_error_ratio(
    const aim_ode3_ctrl *ctrl, const double x[3], const double fine[3], const double err_vec[3], double h)
{
    if (ctrl->rel_scale > 0.0) {
        double sum2 = 0.0;
        for (int32_t d = 0; d < 3; ++d) {
            const double scale = 1e-10 + ctrl->rel_scale * fmax(h, fabs(fine[d] - x[d]));
            const double e = err_vec[d] / (scale * ctrl->pos_tol);
            sum2 += e * e;
        }
        return sqrt(sum2 / 3.0);
    }
    const double err_pos = hypot(hypot(err_vec[0], err_vec[1]), err_vec[2]);
    return isfinite(err_pos) ? (err_pos / ctrl->pos_tol) : INFINITY;
}

int32_t aim_ode3_advance(
    const aim_ode3_problem *prob, const aim_ode3_ctrl *ctrl, const double x_guard[3],
    double x_io[3], double *val_io, double g_io[3], double *gn_io, double u_io[3],
    double *h_io, int32_t *explicit_rejections_io, int32_t *rodas_steps_left_io,
    int32_t *rodas_count_io, int32_t *evals_io, double *accepted_step_out,
    int32_t *used_rodas_out)
{
    if (!prob || !prob->eval_jet || !ctrl || !x_io || !u_io || !h_io ||
        !(ctrl->pos_tol > 0.0) || !(ctrl->h_min > 0.0) || !(ctrl->h_max >= ctrl->h_min) ||
        !isfinite(*h_io)) {
        return AIM_ERR_ARG;
    }
    if (accepted_step_out) *accepted_step_out = 0.0;
    if (used_rodas_out) *used_rodas_out = 0;

    const double *guard_base = x_guard ? x_guard : x_io;
    const double sgn = (prob->direction_sign >= 0) ? 1.0 : -1.0;
    const double cur_val = val_io ? *val_io : 0.0;
    double h = (*h_io > 0.0) ? fmin(*h_io, ctrl->h_max) : ctrl->h_max;
    if (h < ctrl->h_min) h = ctrl->h_min;

    int32_t local_reject = 0, local_rleft = 0, local_rcnt = 0;
    int32_t *rej_ptr = explicit_rejections_io ? explicit_rejections_io : &local_reject;
    int32_t *rleft_ptr = rodas_steps_left_io ? rodas_steps_left_io : &local_rleft;
    int32_t *rcnt_ptr = rodas_count_io ? rodas_count_io : &local_rcnt;
    const int32_t rej_thresh = (ctrl->reject_thresh > 0) ? ctrl->reject_thresh : 3;
    const int32_t rburst = (ctrl->rodas_burst > 0) ? ctrl->rodas_burst : 1;

    double jac[3][3];
    double jac_norm = 0.0;
    int have_jac = 0;

    for (int32_t attempt = 0; attempt < 32; ++attempt) {
        double fine[3] = {x_io[0], x_io[1], x_io[2]};
        double err_vec[3] = {0.0, 0.0, 0.0};
        double end_u[3] = {u_io[0], u_io[1], u_io[2]};
        double end_g[3] = {0.0, 0.0, 0.0};
        double end_val = cur_val, end_gn = 0.0;
        int32_t used_rodas = (*rleft_ptr > 0) && (ctrl->rodas_budget >= 0) &&
                             (ctrl->rodas_budget == 0 || *rcnt_ptr < ctrl->rodas_budget);
        int fallback_rodas = 0;
        int32_t step_rc = AIM_OK;

        if (used_rodas) {
            if (!have_jac) {
                step_rc = aim_ode3_eval_jacobian(prob, x_io, jac, &jac_norm, evals_io);
                if (step_rc != AIM_OK && step_rc != AIM_ERR_CONVERGE) return step_rc;
                if (step_rc == AIM_OK) have_jac = 1;
            }
            if (step_rc == AIM_OK) {
                ++(*rcnt_ptr);
                step_rc = aim_ode3_rodas5p_step(
                    prob, guard_base, x_io, u_io, jac, h, fine, err_vec,
                    end_u, &end_val, end_g, &end_gn, evals_io);
                if (step_rc != AIM_OK && step_rc != AIM_ERR_CONVERGE) return step_rc;
            }
            if (step_rc != AIM_OK) {
                *rleft_ptr = 0;
                *rej_ptr = 0;
                if (h <= 1.01 * ctrl->h_min) return AIM_ERR_CONVERGE;
                h = fmax(ctrl->h_min, 0.5 * h);
                continue;
            }
        } else {
            step_rc = aim_ode3_tsit5_step(
                prob, guard_base, x_io, u_io, h, fine, err_vec,
                end_u, &end_val, end_g, &end_gn, evals_io);
            if (step_rc != AIM_OK && step_rc != AIM_ERR_CONVERGE) return step_rc;
        }

        double err_norm = (step_rc == AIM_OK)
            ? aim_ode3_error_ratio(ctrl, x_io, fine, err_vec, h) : INFINITY;
        if (!isfinite(err_norm)) err_norm = INFINITY;

        int mono_ok = 1;
        if (step_rc == AIM_OK && ctrl->mono_abs_slack >= 0.0) {
            const double slack = ctrl->mono_abs_slack + ctrl->mono_rel_slack * fabs(cur_val);
            mono_ok = sgn * (end_val - cur_val) >= -slack;
        }
        double du = (step_rc == AIM_OK && ctrl->du_lim > 0.0)
            ? hypot(hypot(end_u[0] - u_io[0], end_u[1] - u_io[1]), end_u[2] - u_io[2])
            : 0.0;
        const int acc_check = (step_rc == AIM_OK) && mono_ok && (err_norm <= 1.0) &&
                              (ctrl->du_lim <= 0.0 || du <= ctrl->du_lim);

        if (!used_rodas && !acc_check) {
            if (*rej_ptr < INT32_MAX) ++(*rej_ptr);
            const int try_stall_rodas = ctrl->allow_stiff_stall_fallback && (h <= 1.5 * ctrl->h_min);
            if ((*rej_ptr >= rej_thresh || try_stall_rodas) &&
                (ctrl->rodas_budget >= 0) &&
                (ctrl->rodas_budget == 0 || *rcnt_ptr < ctrl->rodas_budget)) {
                int32_t jrc = AIM_OK;
                if (!have_jac) {
                    jrc = aim_ode3_eval_jacobian(prob, x_io, jac, &jac_norm, evals_io);
                    if (jrc != AIM_OK && jrc != AIM_ERR_CONVERGE) return jrc;
                    if (jrc == AIM_OK) have_jac = 1;
                }
                if (jrc == AIM_OK && (h * jac_norm >= ctrl->rodas_jac_thresh || try_stall_rodas)) {
                    ++(*rcnt_ptr);
                    const int32_t rrc = aim_ode3_rodas5p_step(
                        prob, guard_base, x_io, u_io, jac, h, fine, err_vec,
                        end_u, &end_val, end_g, &end_gn, evals_io);
                    if (rrc != AIM_OK && rrc != AIM_ERR_CONVERGE) return rrc;
                    if (rrc == AIM_OK) {
                        used_rodas = 1;
                        fallback_rodas = 1;
                        step_rc = AIM_OK;
                        err_norm = aim_ode3_error_ratio(ctrl, x_io, fine, err_vec, h);
                        if (!isfinite(err_norm)) err_norm = INFINITY;
                        mono_ok = 1;
                        if (ctrl->mono_abs_slack >= 0.0) {
                            const double slack = ctrl->mono_abs_slack + ctrl->mono_rel_slack * fabs(cur_val);
                            mono_ok = sgn * (end_val - cur_val) >= -slack;
                        }
                        du = (ctrl->du_lim > 0.0)
                            ? hypot(hypot(end_u[0] - u_io[0], end_u[1] - u_io[1]), end_u[2] - u_io[2])
                            : 0.0;
                    }
                }
            }
        }

        const double u_dot = (step_rc == AIM_OK)
            ? (end_u[0] * u_io[0] + end_u[1] * u_io[1] + end_u[2] * u_io[2])
            : -1.0;
        const int can_accept = (step_rc == AIM_OK) && mono_ok &&
                               ((err_norm <= 1.0 && (ctrl->du_lim <= 0.0 || du <= ctrl->du_lim)) ||
                                (ctrl->accept_at_h_min && h <= 1.5 * ctrl->h_min && u_dot > 0.0));
        if (can_accept) {
            x_io[0] = fine[0]; x_io[1] = fine[1]; x_io[2] = fine[2];
            if (val_io) *val_io = end_val;
            if (g_io) { g_io[0] = end_g[0]; g_io[1] = end_g[1]; g_io[2] = end_g[2]; }
            if (gn_io) *gn_io = end_gn;
            u_io[0] = end_u[0]; u_io[1] = end_u[1]; u_io[2] = end_u[2];
            const double grow = (err_norm > 1e-14) ? (0.88 * pow(err_norm, -0.2)) : 2.2;
            *h_io = fmin(ctrl->h_max, fmax(ctrl->h_min, h * fmax(1.0, fmin(2.2, grow))));
            if (used_rodas) {
                if (fallback_rodas) *rleft_ptr = rburst;
                else if (*rleft_ptr > 0) --(*rleft_ptr);
            } else {
                *rej_ptr = 0;
            }
            if (accepted_step_out) *accepted_step_out = h;
            if (used_rodas_out) *used_rodas_out = used_rodas;
            return AIM_OK;
        }

        if (h <= 1.01 * ctrl->h_min) return AIM_ERR_CONVERGE;
        double fac = (step_rc == AIM_OK && isfinite(err_norm) && err_norm > 0.0)
            ? (0.85 * pow(err_norm, -0.2)) : 0.45;
        if (step_rc == AIM_OK && ctrl->du_lim > 0.0 && du > ctrl->du_lim) {
            fac = fmin(fac, 0.70 * (ctrl->du_lim / du));
        }
        fac = fmax(0.15, fmin(0.55, fac));
        const double h_next = fmax(ctrl->h_min, h * fac);
        h = (h_next < 0.99 * h) ? h_next : fmax(ctrl->h_min, 0.5 * h);
    }
    return AIM_ERR_CONVERGE;
}

/* -------------------------------------------------------------------------- *
 * General Stack-Only N <= AIM_ODE_MAX_DIM Engine                             *
 * -------------------------------------------------------------------------- */

int32_t aim_oden_tsit5_step(
    int32_t dim, aim_oden_rhs_fn rhs_fn, void *user, const double *y, const double *dy0,
    double h, double *fine, double *coarse_opt, double *end_dy_opt,
    double *end_aux_opt, int32_t weight_row, double *weighted_inc_out)
{
    if (dim < 1 || dim > AIM_ODE_MAX_DIM || !rhs_fn || !y || !dy0 || !fine || !(h > 0.0) || !isfinite(h)) {
        return AIM_ERR_ARG;
    }
    double k[7][AIM_ODE_MAX_DIM], stage[AIM_ODE_MAX_DIM];
    double end_aux = NAN;
    memcpy(k[0], dy0, (size_t)dim * sizeof(double));
    for (int32_t i = 1; i <= 6; ++i) {
        for (int32_t j = 0; j < dim; ++j) {
            double sum = 0.0;
            for (int32_t l = 0; l < i; ++l) sum += aim_ode_tsit_a[i - 1][l] * k[l][j];
            stage[j] = y[j] + h * sum;
            if (!isfinite(stage[j])) return AIM_ERR_CONVERGE;
        }
        const int32_t rc = rhs_fn(user, stage, k[i], (i == 6) ? &end_aux : NULL);
        if (rc != AIM_OK) return rc;
        for (int32_t j = 0; j < dim; ++j) {
            if (!isfinite(k[i][j])) return AIM_ERR_CONVERGE;
        }
    }
    memcpy(fine, stage, (size_t)dim * sizeof(double));
    if (end_aux_opt) *end_aux_opt = end_aux;
    if (weight_row >= 0 && weight_row < dim && weighted_inc_out) {
        double inc = 0.0;
        for (int32_t i = 0; i < 6; ++i) inc += aim_ode_tsit_a[5][i] * k[i][weight_row];
        *weighted_inc_out = h * inc;
    }
    if (coarse_opt) {
        for (int32_t j = 0; j < dim; ++j) {
            double err = 0.0;
            for (int32_t i = 0; i < 7; ++i) err += aim_ode_tsit_btilde[i] * k[i][j];
            coarse_opt[j] = fine[j] - h * err;
            if (!isfinite(coarse_opt[j])) return AIM_ERR_CONVERGE;
        }
    }
    if (end_dy_opt) memcpy(end_dy_opt, k[6], (size_t)dim * sizeof(double));
    return AIM_OK;
}

int32_t aim_oden_rodas5p_step(
    int32_t dim, aim_oden_rhs_fn rhs_fn, void *user, const double *y, const double *dy0,
    const double *jac_rowmajor, double h, double *fine, double *coarse_opt,
    double *end_dy_opt, double *end_aux_opt, int32_t weight_row, double *weighted_inc_out)
{
    if (dim < 1 || dim > AIM_ODE_MAX_DIM || !rhs_fn || !y || !dy0 || !jac_rowmajor ||
        !fine || !(h > 0.0) || !isfinite(h)) {
        return AIM_ERR_ARG;
    }
    double lu[AIM_ODE_MAX_DIM * AIM_ODE_MAX_DIM];
    int32_t piv[AIM_ODE_MAX_DIM];
    double k[8][AIM_ODE_MAX_DIM], stage[AIM_ODE_MAX_DIM], deriv[AIM_ODE_MAX_DIM], rhs[AIM_ODE_MAX_DIM];

    for (int32_t row = 0; row < dim; ++row) {
        for (int32_t col = 0; col < dim; ++col) {
            const size_t idx = (size_t)row * (size_t)dim + (size_t)col;
            lu[idx] = (row == col ? 1.0 : 0.0) - aim_ode_rodas_gamma * h * jac_rowmajor[idx];
            if (!isfinite(lu[idx])) return AIM_ERR_CONVERGE;
        }
    }
    if (aim_dgetrf(dim, lu, piv, NULL) != AIM_OK) return AIM_ERR_CONVERGE;
    for (int32_t j = 0; j < dim; ++j) rhs[j] = aim_ode_rodas_gamma * h * dy0[j];
    if (aim_dgetrs(dim, 1, lu, piv, rhs, k[0]) != AIM_OK) return AIM_ERR_CONVERGE;
    for (int32_t j = 0; j < dim; ++j) {
        if (!isfinite(k[0][j])) return AIM_ERR_CONVERGE;
    }

    for (int32_t i = 1; i < 8; ++i) {
        for (int32_t j = 0; j < dim; ++j) {
            double sum = 0.0;
            for (int32_t l = 0; l < i; ++l) sum += aim_ode_rodas_A[i][l] * k[l][j];
            stage[j] = y[j] + sum;
            if (!isfinite(stage[j])) return AIM_ERR_CONVERGE;
        }
        const int32_t rc = rhs_fn(user, stage, deriv, NULL);
        if (rc != AIM_OK) return rc;
        for (int32_t j = 0; j < dim; ++j) {
            double sum = aim_ode_rodas_gamma * h * deriv[j];
            for (int32_t l = 0; l < i; ++l) sum += aim_ode_rodas_gamma * aim_ode_rodas_C[i][l] * k[l][j];
            rhs[j] = sum;
        }
        if (aim_dgetrs(dim, 1, lu, piv, rhs, k[i]) != AIM_OK) return AIM_ERR_CONVERGE;
        for (int32_t j = 0; j < dim; ++j) {
            if (!isfinite(k[i][j])) return AIM_ERR_CONVERGE;
        }
    }

    for (int32_t j = 0; j < dim; ++j) {
        double sum = k[7][j];
        for (int32_t i = 0; i < 7; ++i) sum += aim_ode_rodas_A[7][i] * k[i][j];
        if (j == weight_row && weighted_inc_out) *weighted_inc_out = sum;
        fine[j] = y[j] + sum;
        if (!isfinite(fine[j])) return AIM_ERR_CONVERGE;
        if (coarse_opt) {
            coarse_opt[j] = fine[j] - k[7][j];
            if (!isfinite(coarse_opt[j])) return AIM_ERR_CONVERGE;
        }
    }
    if (end_dy_opt || end_aux_opt) {
        double end_deriv[AIM_ODE_MAX_DIM], end_aux = NAN;
        const int32_t rc = rhs_fn(user, fine, end_deriv, end_aux_opt ? &end_aux : NULL);
        if (rc != AIM_OK) return rc;
        if (end_dy_opt) memcpy(end_dy_opt, end_deriv, (size_t)dim * sizeof(double));
        if (end_aux_opt) *end_aux_opt = end_aux;
    }
    return AIM_OK;
}

static double aim_oden_error_norm(
    int32_t dim, const double *y, const double *fine, const double *coarse,
    double abs_tol, double rel_tol, double *err_out)
{
    double max_ratio = 0.0;
    for (int32_t j = 0; j < dim; ++j) {
        const double err = fabs(fine[j] - coarse[j]);
        if (err_out) err_out[j] = err;
        const double scale = abs_tol + rel_tol * fmax(fabs(y[j]), fabs(fine[j]));
        const double r = err / fmax(scale, DBL_MIN);
        if (!isfinite(r)) return INFINITY;
        if (r > max_ratio) max_ratio = r;
    }
    return max_ratio;
}

int32_t aim_oden_advance_step(
    int32_t dim, aim_oden_rhs_fn rhs_fn, aim_oden_jac_fn jac_fn, void *user,
    double abs_tol, double rel_tol, double h_min, double h_max,
    int32_t reject_thresh, double rodas_jac_thresh, int32_t rodas_burst,
    double *y_io, double *dy_io, double *h_io,
    int32_t *explicit_rejections_io, int32_t *rodas_steps_left_io,
    double *err_out, double *accepted_step_out, int32_t *used_rodas_out)
{
    if (dim < 1 || dim > AIM_ODE_MAX_DIM || !rhs_fn || !y_io || !dy_io || !h_io ||
        !(abs_tol > 0.0) || rel_tol < 0.0 || !(h_min > 0.0) || !(h_max >= h_min) || !isfinite(*h_io)) {
        return AIM_ERR_ARG;
    }
    if (accepted_step_out) *accepted_step_out = 0.0;
    if (used_rodas_out) *used_rodas_out = 0;

    double h = (*h_io > 0.0) ? fmin(*h_io, h_max) : h_max;
    if (h < h_min) h = h_min;

    int32_t local_reject = 0, local_rleft = 0;
    int32_t *rej_ptr = explicit_rejections_io ? explicit_rejections_io : &local_reject;
    int32_t *rleft_ptr = rodas_steps_left_io ? rodas_steps_left_io : &local_rleft;
    const int32_t rej_lim = (reject_thresh > 0) ? reject_thresh : 3;
    const int32_t rburst = (rodas_burst > 0) ? rodas_burst : 3;

    double fine[AIM_ODE_MAX_DIM], coarse[AIM_ODE_MAX_DIM], end_dy[AIM_ODE_MAX_DIM];
    double err_local[AIM_ODE_MAX_DIM], jac[AIM_ODE_MAX_DIM * AIM_ODE_MAX_DIM];

    for (int32_t attempt = 0; attempt < 48; ++attempt) {
        int32_t used_rodas = (jac_fn != NULL) && (*rleft_ptr > 0);
        int32_t step_rc = AIM_OK;
        double jac_norm = 0.0;

        if (used_rodas) {
            step_rc = jac_fn(user, y_io, dy_io, jac, &jac_norm);
            if (step_rc != AIM_OK && step_rc != AIM_ERR_CONVERGE) return step_rc;
            if (step_rc == AIM_OK) {
                step_rc = aim_oden_rodas5p_step(
                    dim, rhs_fn, user, y_io, dy_io, jac, h,
                    fine, coarse, end_dy, NULL, -1, NULL);
                if (step_rc != AIM_OK && step_rc != AIM_ERR_CONVERGE) return step_rc;
            }
            if (step_rc != AIM_OK) {
                *rleft_ptr = 0;
                *rej_ptr = 0;
                if (h <= 1.01 * h_min) return AIM_ERR_CONVERGE;
                h = fmax(h_min, 0.5 * h);
                continue;
            }
        } else {
            step_rc = aim_oden_tsit5_step(
                dim, rhs_fn, user, y_io, dy_io, h,
                fine, coarse, end_dy, NULL, -1, NULL);
            if (step_rc != AIM_OK && step_rc != AIM_ERR_CONVERGE) return step_rc;
        }

        double err = (step_rc == AIM_OK)
            ? aim_oden_error_norm(dim, y_io, fine, coarse, abs_tol, rel_tol, err_local) : INFINITY;

        if (!used_rodas && jac_fn != NULL && (step_rc != AIM_OK || err > 1.0)) {
            if (*rej_ptr < INT32_MAX) ++(*rej_ptr);
            if (*rej_ptr >= rej_lim || h <= 1.5 * h_min) {
                const int32_t jrc = jac_fn(user, y_io, dy_io, jac, &jac_norm);
                if (jrc != AIM_OK && jrc != AIM_ERR_CONVERGE) return jrc;
                if (jrc == AIM_OK && (h * jac_norm >= rodas_jac_thresh || h <= 1.5 * h_min)) {
                    const int32_t rrc = aim_oden_rodas5p_step(
                        dim, rhs_fn, user, y_io, dy_io, jac, h,
                        fine, coarse, end_dy, NULL, -1, NULL);
                    if (rrc != AIM_OK && rrc != AIM_ERR_CONVERGE) return rrc;
                    if (rrc == AIM_OK) {
                        used_rodas = 1;
                        *rleft_ptr = rburst;
                        step_rc = AIM_OK;
                        err = aim_oden_error_norm(dim, y_io, fine, coarse, abs_tol, rel_tol, err_local);
                    }
                }
            }
        }

        if (step_rc == AIM_OK && err <= 1.0) {
            memcpy(y_io, fine, (size_t)dim * sizeof(double));
            memcpy(dy_io, end_dy, (size_t)dim * sizeof(double));
            if (err_out) memcpy(err_out, err_local, (size_t)dim * sizeof(double));
            const double fac = (err > 1e-16) ? (0.9 * pow(err, -0.2)) : 3.0;
            *h_io = fmax(h_min, h * fmax(0.8, fmin(3.0, fac)));
            if (used_rodas) {
                if (*rleft_ptr > 0) --(*rleft_ptr);
            } else {
                *rej_ptr = 0;
            }
            if (accepted_step_out) *accepted_step_out = h;
            if (used_rodas_out) *used_rodas_out = used_rodas;
            return AIM_OK;
        }

        if (h <= 1.01 * h_min) return AIM_ERR_CONVERGE;
        double fac = (step_rc == AIM_OK && isfinite(err) && err > 0.0) ? (0.85 * pow(err, -0.2)) : 0.25;
        fac = fmax(0.15, fmin(0.5, fac));
        const double h_next = fmax(h_min, h * fac);
        h = (h_next < 0.99 * h) ? h_next : fmax(h_min, 0.5 * h);
    }
    return AIM_ERR_CONVERGE;
}
