/*
 * Biegler-Koenig natural-flow coordinates for AIM basins.
 *
 * A basin is split into a radial core inside a beta sphere and the exterior
 * tube swept out by reverse density-gradient trajectories. The tube Jacobian
 * is integrated from div(v); radial and angular cubature are adaptive within
 * explicit budgets, and reductions are folded in fixed index order after
 * parallel stream evaluation.
 *
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"

enum { AIM_FLOW_DIM = 10, AIM_FLOW_PROPERTIES = 6,
       AIM_FLOW_ANGULAR_ORDER = 7, AIM_FLOW_REFINE_BATCH = 8 };

typedef struct aim_flow_state {
    const aim_wfn *wfn;
    const aim_density_source *source;
    aim_kinetic_eval_fn kinetic_eval;
    void *kinetic_user;
    double *kinetic_scratch;
    const double *origin;
    double *scratch;
    uint8_t mirror_axes;
} aim_flow_state;

typedef struct aim_flow_sample_vec {
    double *xyz;
    double *wts;
    size_t  len;
    size_t  cap;
} aim_flow_sample_vec;

typedef struct aim_flow_stream {
    double value[AIM_FLOW_PROPERTIES];
    double radial_error[AIM_FLOW_PROPERTIES];
    double launch_outward;
    double parameter;
    int32_t status;
    int32_t steps;
    int32_t sink_status;
    aim_flow_sample_vec samples;
} aim_flow_stream;

typedef struct aim_flow_patch {
    double lo[2];
    double hi[2];
    double value[AIM_FLOW_PROPERTIES];
    double error[2][AIM_FLOW_PROPERTIES];
    double radial_error[AIM_FLOW_PROPERTIES];
    int32_t failed;
    uint8_t samples_cached;
    double *sample_xyz;
    double *sample_wts;
    size_t sample_len;
} aim_flow_patch;

typedef struct aim_flow_patch_rank {
    double score;
    size_t index;
} aim_flow_patch_rank;

typedef struct aim_flow_eval_job {
    const aim_wfn *wfn;
    const aim_density_source *source;
    aim_kinetic_eval_fn kinetic_eval;
    void *kinetic_user;
    aim_int kinetic_n_scratch;
    const double *center;
    const double *origin;
    double beta;
    double rotation;
    double pole[3];
    double right[3];
    double up[3];
    double cutoff;
    double step_tolerance;
    double radial_tolerance;
    int32_t max_radial_panels;
    uint8_t mirror_axes;
    int32_t basin_idx;
    int32_t atom_idx;
    aim_flow_sample_sink_fn sample_sink;
    void *sample_user;
    int32_t collect_samples;
    const aim_flow_patch *patches;
    const size_t *indices;
    size_t patch_count;
    aim_flow_stream *streams;
} aim_flow_eval_job;

typedef struct aim_flow_radial_panel {
    double lo;
    double hi;
    double value[AIM_FLOW_PROPERTIES];
    double error[AIM_FLOW_PROPERTIES];
} aim_flow_radial_panel;

static const double aim_flow_angular_node[AIM_FLOW_ANGULAR_ORDER] = {
    -0.9604912687080203, -0.7745966692414834, -0.43424374934680256, 0.0,
     0.43424374934680256,  0.7745966692414834,  0.9604912687080203
};
static const double aim_flow_angular_k[AIM_FLOW_ANGULAR_ORDER] = {
    0.10465622602646727, 0.26848808986833344, 0.4013974147759622,
    0.45091653865847414, 0.4013974147759622, 0.26848808986833344,
    0.10465622602646727
};
static const double aim_flow_angular_g[AIM_FLOW_ANGULAR_ORDER] = {
    0.0, 5.0 / 9.0, 0.0, 8.0 / 9.0, 0.0, 5.0 / 9.0, 0.0
};

static void aim_flow_fields(const aim_flow_state *state, const double xyz[3], double *rho,
                              double gradient[3], double hessian[9], double *laplacian,
                              double *G, double *K)
{
    const int32_t need_order = (hessian || laplacian) ? 2 : (gradient ? 1 : 0);
    if (state->source) {
        double r = NAN;
        double g[3] = {NAN, NAN, NAN};
        double h[9] = {NAN, NAN, NAN, NAN, NAN, NAN, NAN, NAN, NAN};
        double g_val = 0.0, k_val = 0.0;
        int32_t rc = AIM_OK;
        if ((G || K) && state->kinetic_eval) {
            if (!aim_wfx_4c_try_eval_with_kinetic(
                    state->source, state->kinetic_eval, state->kinetic_user, xyz, need_order,
                    state->scratch, &r, g, h, &g_val, &k_val, &rc)) {
                rc = state->source->eval(state->source->user, xyz, need_order, state->scratch, &r, g, h);
                if (state->kinetic_eval(state->kinetic_user, xyz, state->kinetic_scratch, &g_val, &k_val) != AIM_OK) {
                    g_val = NAN;
                    k_val = NAN;
                }
            }
        } else {
            rc = state->source->eval(state->source->user, xyz, need_order, state->scratch, &r, g, h);
        }
        if (rc != AIM_OK) r = NAN;
        if (rho) *rho = r;
        if (gradient) memcpy(gradient, g, sizeof(g));
        if (hessian) memcpy(hessian, h, sizeof(h));
        if (laplacian) *laplacian = h[0] + h[4] + h[8];
        if (G) *G = g_val;
        if (K) *K = k_val;
        return;
    }
    const int32_t wfn_order = (hessian || laplacian || G || K) ? 2 : (gradient ? 1 : 0);
    aim_eval_density_point_buf(state->wfn, xyz, wfn_order, state->scratch, rho, gradient, hessian,
                                 laplacian, G, K);
}

static double aim_flow_density(const aim_flow_state *state, const double xyz[3])
{
    double rho = NAN;
    if (state->source) {
        if (state->source->eval(state->source->user, xyz, 0, state->scratch, &rho, NULL, NULL) != AIM_OK) {
            return NAN;
        }
        return rho;
    }
    aim_eval_density_point_buf(state->wfn, xyz, 0, state->scratch, &rho, NULL, NULL, NULL, NULL, NULL);
    return rho;
}

static void aim_flow_properties(const aim_flow_state *state, const double xyz[3],
                                  double rho, double G, double K, double out[AIM_FLOW_PROPERTIES])
{
    out[0] = rho;
    for (int32_t axis = 0; axis < 3; ++axis) {
        out[1 + axis] = (state->mirror_axes & (uint8_t)(1u << axis)) ? 0.0 :
                        -(xyz[axis] - state->origin[axis]) * rho;
    }
    out[4] = G;
    out[5] = K;
}

/* v = -grad(rho)/(|grad(rho)| + eps rho) follows the reverse gradient
 * trajectories while regularizing their speed. The fourth state is log J. */
static int aim_flow_rhs_with_rho(const void *data, const double y[AIM_FLOW_DIM],
                                    double derivative[AIM_FLOW_DIM], double *rho_out)
{
    const aim_flow_state *state = (const aim_flow_state *)data;
    double rho = 0.0, gradient[3], hessian[9], laplacian = 0.0, G = 0.0, K = 0.0;
    aim_flow_fields(state, y, &rho, gradient, hessian, &laplacian, &G, &K);
    if (rho_out) *rho_out = rho;
    double norm = hypot(hypot(gradient[0], gradient[1]), gradient[2]);
    if (!(rho > 0.0) || !(norm > 0.0) || !isfinite(rho) || !isfinite(norm) || y[3] > 90.0) return 0;

    const double epsilon = 1e-5;
    const double scale = norm + epsilon * rho;
    double direction[3];
    for (int32_t axis = 0; axis < 3; ++axis) {
        direction[axis] = gradient[axis] / norm;
        derivative[axis] = -gradient[axis] / scale;
    }
    double normal_curvature = 0.0;
    for (int32_t row = 0; row < 3; ++row) {
        for (int32_t col = 0; col < 3; ++col) {
            normal_curvature += direction[row] * hessian[3 * row + col] * direction[col];
        }
    }
    derivative[3] = ((norm / scale) * (normal_curvature + epsilon * norm) - laplacian) / scale;
    const double jacobian = exp(y[3]);
    double local[AIM_FLOW_PROPERTIES];
    aim_flow_properties(state, y, rho, G, K, local);
    for (int32_t i = 0; i < AIM_FLOW_PROPERTIES; ++i) derivative[4 + i] = jacobian * local[i];
    for (int32_t i = 0; i < AIM_FLOW_DIM; ++i) if (!isfinite(derivative[i])) return 0;
    return 1;
}

static int aim_flow_rhs(const void *data, const double y[AIM_FLOW_DIM],
                          double derivative[AIM_FLOW_DIM])
{
    return aim_flow_rhs_with_rho(data, y, derivative, NULL);
}

static int aim_flow_sample_push(aim_flow_sample_vec *vec, const double xyz[3], double weight)
{
    if (!vec) return 0;
    if (vec->len == vec->cap) {
        size_t next = vec->cap > 0 ? vec->cap * 2u : 256u;
        if (next < vec->cap || next > SIZE_MAX / (3u * sizeof(double))) return 0;
        double *nxyz = (double *)realloc(vec->xyz, next * 3u * sizeof(double));
        if (!nxyz) return 0;
        vec->xyz = nxyz;
        double *nwts = (double *)realloc(vec->wts, next * sizeof(double));
        if (!nwts) return 0;
        vec->wts = nwts;
        vec->cap = next;
    }
    vec->xyz[3u * vec->len + 0u] = xyz[0];
    vec->xyz[3u * vec->len + 1u] = xyz[1];
    vec->xyz[3u * vec->len + 2u] = xyz[2];
    vec->wts[vec->len] = weight;
    ++vec->len;
    return 1;
}

static const double aim_flow_dopri_a[6][6] = {
    {1.0 / 5.0},
    {3.0 / 40.0, 9.0 / 40.0},
    {44.0 / 45.0, -56.0 / 15.0, 32.0 / 9.0},
    {19372.0 / 6561.0, -25360.0 / 2187.0, 64448.0 / 6561.0, -212.0 / 729.0},
    {9017.0 / 3168.0, -355.0 / 33.0, 46732.0 / 5247.0, 49.0 / 176.0, -5103.0 / 18656.0},
    {35.0 / 384.0, 0.0, 500.0 / 1113.0, 125.0 / 192.0, -2187.0 / 6784.0, 11.0 / 84.0}
};

/* Dormand–Prince 5(4), fixed-size workspace: no VLAs and no hidden state. */
static int aim_flow_dopri_rho(const aim_flow_state *state, const double y[AIM_FLOW_DIM],
                                const double start_derivative[AIM_FLOW_DIM], double h,
                                double fine[AIM_FLOW_DIM], double coarse[AIM_FLOW_DIM],
                                double end_derivative[AIM_FLOW_DIM],
                                double stage_xyz_out[6][3], double stage_ljac_out[6],
                                double *end_rho_out)
{
    static const double b4[7] = {
        5179.0 / 57600.0, 0.0, 7571.0 / 16695.0, 393.0 / 640.0,
        -92097.0 / 339200.0, 187.0 / 2100.0, 1.0 / 40.0
    };
    double k[7][AIM_FLOW_DIM], stage[AIM_FLOW_DIM];
    double end_rho = NAN;
    memcpy(k[0], start_derivative, sizeof(k[0]));
    if (stage_xyz_out && stage_ljac_out) {
        stage_xyz_out[0][0] = y[0];
        stage_xyz_out[0][1] = y[1];
        stage_xyz_out[0][2] = y[2];
        stage_ljac_out[0] = y[3];
    }
    for (int32_t i = 1; i <= 6; ++i) {
        for (int32_t j = 0; j < AIM_FLOW_DIM; ++j) {
            double sum = 0.0;
            for (int32_t l = 0; l < i; ++l) sum += aim_flow_dopri_a[i - 1][l] * k[l][j];
            stage[j] = y[j] + h * sum;
        }
        if (stage_xyz_out && stage_ljac_out && i < 6) {
            stage_xyz_out[i][0] = stage[0];
            stage_xyz_out[i][1] = stage[1];
            stage_xyz_out[i][2] = stage[2];
            stage_ljac_out[i] = stage[3];
        }
        if ((i < 6 || coarse || end_derivative) &&
            !aim_flow_rhs_with_rho(state, stage, k[i], (i == 6) ? &end_rho : NULL)) return 0;
    }
    memcpy(fine, stage, sizeof(stage));
    if (end_rho_out) *end_rho_out = end_rho;
    if (coarse) {
        for (int32_t j = 0; j < AIM_FLOW_DIM; ++j) {
            double sum = 0.0;
            for (int32_t i = 0; i < 7; ++i) sum += b4[i] * k[i][j];
            coarse[j] = y[j] + h * sum;
        }
    }
    if (end_derivative) memcpy(end_derivative, k[6], sizeof(k[6]));
    return 1;
}

static int aim_flow_dopri(const aim_flow_state *state, const double y[AIM_FLOW_DIM],
                            const double start_derivative[AIM_FLOW_DIM], double h,
                            double fine[AIM_FLOW_DIM], double coarse[AIM_FLOW_DIM],
                            double end_derivative[AIM_FLOW_DIM],
                            double stage_xyz_out[6][3], double stage_ljac_out[6])
{
    return aim_flow_dopri_rho(state, y, start_derivative, h, fine, coarse, end_derivative,
                                stage_xyz_out, stage_ljac_out, NULL);
}

static const double aim_flow_core_node[8] = {
    0.99145537112081263921, 0.94910791234275852453, 0.86486442335976907279, 0.74153118559939443986,
    0.58608723546769113029, 0.40584515137739716691, 0.20778495500789846760, 0.0
};
static const double aim_flow_core_kweight[8] = {
    0.02293532201052922496, 0.06309209262997855329, 0.10479001032225018384, 0.14065325971552591875,
    0.16900472663926790283, 0.19035057806478540991, 0.20443294007529889241, 0.20948214108472782801
};

static void aim_flow_core_rule(const aim_flow_state *state, const double center[3], const double normal[3],
                                 double lo, double hi, aim_flow_radial_panel *panel)
{
    static const double gauss_weight[8] = {
        0.0, 0.12948496616886969327, 0.0, 0.27970539148927666790,
        0.0, 0.38183005050511894495, 0.0, 0.41795918367346938776
    };
    const double midpoint = 0.5 * (lo + hi);
    const double halfwidth = 0.5 * (hi - lo);
    double gauss[AIM_FLOW_PROPERTIES] = {0.0};
    memset(panel->value, 0, sizeof(panel->value));
    panel->lo = lo;
    panel->hi = hi;
    for (int32_t i = 0; i < 8; ++i) {
        const int32_t n_sign = i == 7 ? 1 : 2;
        for (int32_t side = 0; side < n_sign; ++side) {
            const double r = midpoint + (side == 0 ? -1.0 : 1.0) * halfwidth * aim_flow_core_node[i];
            double xyz[3], rho = 0.0, G = 0.0, K = 0.0, value[AIM_FLOW_PROPERTIES];
            for (int32_t axis = 0; axis < 3; ++axis) xyz[axis] = center[axis] + r * normal[axis];
            aim_flow_fields(state, xyz, &rho, NULL, NULL, NULL, &G, &K);
            aim_flow_properties(state, xyz, rho, G, K, value);
            const double radial_measure = halfwidth * r * r;
            for (int32_t k = 0; k < AIM_FLOW_PROPERTIES; ++k) {
                panel->value[k] += radial_measure * aim_flow_core_kweight[i] * value[k];
                if (gauss_weight[i] > 0.0) gauss[k] += radial_measure * gauss_weight[i] * value[k];
            }
        }
    }
    for (int32_t k = 0; k < AIM_FLOW_PROPERTIES; ++k) panel->error[k] = fabs(panel->value[k] - gauss[k]);
}

static void aim_flow_push_trace_step(const aim_flow_state *state, const double y[AIM_FLOW_DIM],
                                       const double d0[AIM_FLOW_DIM], const double y1[AIM_FLOW_DIM],
                                       const double d1[AIM_FLOW_DIM], double h_step, double tolerance,
                                       double stage_xyz[6][3], const double stage_ljac[6],
                                       aim_flow_stream *stream, aim_flow_sample_vec *sample_vec, int *err_out)
{
    static const double gl2_t[2] = {0.21132486540518711775, 0.78867513459481288225};
    static const double gl3_t[3] = {0.11270166537925831148, 0.5, 0.88729833462074168852};
    static const double gl3_w[3] = {5.0 / 18.0, 8.0 / 18.0, 5.0 / 18.0};
    const double n_ref = y1[4] - y[4];
    const double step_err_tol = fmax(0.25 * tolerance, 1e-8) * fmax(fabs(n_ref), 1e-12);
    double gl2_xyz[2][3], gl2_w[2], gl2_n = 0.0;
    int gl2_ok = 1;
    for (int32_t k = 0; k < 2; ++k) {
        const double t = gl2_t[k], u = 1.0 - t;
        const double h00 = u * u * (1.0 + 2.0 * t);
        const double h10 = t * u * u;
        const double h01 = t * t * (1.0 + 2.0 * u);
        const double h11 = -t * t * u;
        for (int32_t d = 0; d < 3; ++d) {
            gl2_xyz[k][d] = h00 * y[d] + h10 * h_step * d0[d] + h01 * y1[d] + h11 * h_step * d1[d];
        }
        const double lj = h00 * y[3] + h10 * h_step * d0[3] + h01 * y1[3] + h11 * h_step * d1[3];
        if (!isfinite(lj) || lj > 90.0) { gl2_ok = 0; break; }
        gl2_w[k] = 0.5 * h_step * exp(lj);
        const double rho_k = aim_flow_density(state, gl2_xyz[k]);
        if (!isfinite(rho_k)) { gl2_ok = 0; break; }
        gl2_n += gl2_w[k] * rho_k;
    }
    if (gl2_ok && fabs(gl2_n - n_ref) <= step_err_tol) {
        for (int32_t k = 0; k < 2; ++k) {
            if (!aim_flow_sample_push(sample_vec, gl2_xyz[k], gl2_w[k])) {
                stream->sink_status = AIM_ERR_NOMEM;
                *err_out = 10;
                return;
            }
        }
        *err_out = 0;
        return;
    }
    double gl3_xyz[3][3], gl3_w_out[3], gl3_n = 0.0;
    int gl3_ok = 1;
    for (int32_t k = 0; k < 3; ++k) {
        const double t = gl3_t[k], u = 1.0 - t;
        const double h00 = u * u * (1.0 + 2.0 * t);
        const double h10 = t * u * u;
        const double h01 = t * t * (1.0 + 2.0 * u);
        const double h11 = -t * t * u;
        for (int32_t d = 0; d < 3; ++d) {
            gl3_xyz[k][d] = h00 * y[d] + h10 * h_step * d0[d] + h01 * y1[d] + h11 * h_step * d1[d];
        }
        const double lj = h00 * y[3] + h10 * h_step * d0[3] + h01 * y1[3] + h11 * h_step * d1[3];
        if (!isfinite(lj) || lj > 90.0) { gl3_ok = 0; break; }
        gl3_w_out[k] = gl3_w[k] * h_step * exp(lj);
        const double rho_k = aim_flow_density(state, gl3_xyz[k]);
        if (!isfinite(rho_k)) { gl3_ok = 0; break; }
        gl3_n += gl3_w_out[k] * rho_k;
    }
    if (gl3_ok && fabs(gl3_n - n_ref) <= step_err_tol) {
        for (int32_t k = 0; k < 3; ++k) {
            if (!aim_flow_sample_push(sample_vec, gl3_xyz[k], gl3_w_out[k])) {
                stream->sink_status = AIM_ERR_NOMEM;
                *err_out = 10;
                return;
            }
        }
        *err_out = 0;
        return;
    }
    for (int32_t l = 0; l < 6; ++l) {
        const double b5 = aim_flow_dopri_a[5][l];
        if (b5 == 0.0) continue;
        if (!aim_flow_sample_push(sample_vec, stage_xyz[l], h_step * b5 * exp(stage_ljac[l]))) {
            stream->sink_status = AIM_ERR_NOMEM;
            *err_out = 10;
            return;
        }
    }
    *err_out = 0;
}

static int aim_flow_integrate_core(const aim_flow_state *state, const double center[3],
                                     const double normal[3], double beta, double tolerance,
                                     int32_t max_panels, aim_flow_radial_panel *panel,
                                     aim_flow_stream *stream, aim_flow_sample_vec *sample_vec)
{
    double init_bounds[32];
    size_t n_init_bounds = 0;
    if (max_panels >= 7) {
        static const double base_bounds[8] = {0.0, 1.0 / 64.0, 1.0 / 32.0, 1.0 / 16.0,
                                              1.0 / 8.0, 1.0 / 4.0, 1.0 / 2.0, 1.0};
        double inner[20];
        size_t n_inner = 0;
        const size_t max_extra = (size_t)max_panels > 14u ? ((size_t)max_panels / 3u - 6u) : 0u;
        const size_t inner_cap = max_extra < 18u ? max_extra : 18u;
        const double rho0 = aim_flow_density(state, center);
        double s = 1.0 / 64.0;
        if (isfinite(rho0) && rho0 > 0.0) {
            while (n_inner < inner_cap && s > (1.0 / 4194304.0)) {
                double xyz_s[3];
                for (int32_t axis = 0; axis < 3; ++axis) xyz_s[axis] = center[axis] + beta * s * normal[axis];
                const double rhos = aim_flow_density(state, xyz_s);
                if (!isfinite(rhos) || rhos >= 0.25 * rho0) break;
                s *= 0.5;
                inner[n_inner++] = s;
            }
        }
        init_bounds[n_init_bounds++] = 0.0;
        for (size_t k = n_inner; k > 0; --k) init_bounds[n_init_bounds++] = inner[k - 1u];
        for (size_t k = 1; k < 8u; ++k) init_bounds[n_init_bounds++] = base_bounds[k];
    } else {
        const size_t kmax = (size_t)(max_panels > 1 ? max_panels : 1);
        init_bounds[n_init_bounds++] = 0.0;
        for (size_t k = 1; k <= kmax; ++k) {
            init_bounds[n_init_bounds++] = (double)k / (double)kmax;
        }
    }
    size_t n_panel = n_init_bounds - 1u;
    for (size_t i = 0; i < n_panel; ++i) {
        aim_flow_core_rule(state, center, normal, beta * init_bounds[i], beta * init_bounds[i + 1], &panel[i]);
    }
    double total[AIM_FLOW_PROPERTIES] = {0.0}, error[AIM_FLOW_PROPERTIES] = {0.0};
    for (;;) {
        memset(total, 0, sizeof(total));
        memset(error, 0, sizeof(error));
        for (size_t i = 0; i < n_panel; ++i) {
            for (int32_t k = 0; k < AIM_FLOW_PROPERTIES; ++k) {
                total[k] += panel[i].value[k];
                error[k] += panel[i].error[k];
            }
        }
        double max_scaled_error = 0.0;
        for (int32_t k = 0; k < AIM_FLOW_PROPERTIES; ++k) {
            const double scale = k == 0 ? 1.0 : fmax(1.0, fabs(total[k]));
            max_scaled_error = fmax(max_scaled_error, error[k] / scale);
        }
        if (max_scaled_error <= tolerance) break;
        if (n_panel >= (size_t)max_panels) return 9;
        size_t worst = 0;
        double worst_score = -1.0;
        for (size_t i = 0; i < n_panel; ++i) {
            double score = 0.0;
            for (int32_t k = 0; k < AIM_FLOW_PROPERTIES; ++k) {
                const double scale = k == 0 ? 1.0 : fmax(1.0, fabs(total[k]));
                score = fmax(score, panel[i].error[k] / scale);
            }
            if (score > worst_score) { worst_score = score; worst = i; }
        }
        const double midpoint = 0.5 * (panel[worst].lo + panel[worst].hi);
        if (!(midpoint > panel[worst].lo && midpoint < panel[worst].hi)) return 9;
        aim_flow_radial_panel left, right;
        aim_flow_core_rule(state, center, normal, panel[worst].lo, midpoint, &left);
        aim_flow_core_rule(state, center, normal, midpoint, panel[worst].hi, &right);
        panel[worst] = left;
        panel[n_panel++] = right;
    }
    if (sample_vec) {
        static const double gauss_weight[8] = {
            0.0, 0.12948496616886969327, 0.0, 0.27970539148927666790,
            0.0, 0.38183005050511894495, 0.0, 0.41795918367346938776
        };
        const double panel_share = 0.1 * tolerance / (double)(n_panel > 0 ? n_panel : 1u);
        for (size_t ip = 0; ip < n_panel; ++ip) {
            double p_scaled = 0.0;
            for (int32_t k = 0; k < AIM_FLOW_PROPERTIES; ++k) {
                const double scale = k == 0 ? 1.0 : fmax(1.0, fabs(total[k]));
                p_scaled = fmax(p_scaled, panel[ip].error[k] / scale);
            }
            const double midpoint = 0.5 * (panel[ip].lo + panel[ip].hi);
            const double halfwidth = 0.5 * (panel[ip].hi - panel[ip].lo);
            double min_nuc_dist = DBL_MAX;
            if (state->wfn && state->wfn->atom_xyz) {
                double mxyz[3];
                for (int32_t axis = 0; axis < 3; ++axis) mxyz[axis] = center[axis] + midpoint * normal[axis];
                for (int32_t a = 0; a < state->wfn->n_atoms; ++a) {
                    const double dx = mxyz[0] - state->wfn->atom_xyz[3 * a + 0];
                    const double dy = mxyz[1] - state->wfn->atom_xyz[3 * a + 1];
                    const double dz = mxyz[2] - state->wfn->atom_xyz[3 * a + 2];
                    const double dist = sqrt(dx * dx + dy * dy + dz * dz);
                    if (dist < min_nuc_dist) min_nuc_dist = dist;
                }
            } else if (state->source && state->source->center_xyz) {
                double mxyz[3];
                for (int32_t axis = 0; axis < 3; ++axis) mxyz[axis] = center[axis] + midpoint * normal[axis];
                for (int32_t a = 0; a < state->source->n_centers; ++a) {
                    const double dx = mxyz[0] - state->source->center_xyz[3 * a + 0];
                    const double dy = mxyz[1] - state->source->center_xyz[3 * a + 1];
                    const double dz = mxyz[2] - state->source->center_xyz[3 * a + 2];
                    const double dist = sqrt(dx * dx + dy * dy + dz * dz);
                    if (dist < min_nuc_dist) min_nuc_dist = dist;
                }
            }
            const int near_nuc = (panel[ip].lo == 0.0) || (min_nuc_dist < 4.0 * halfwidth);
            const int use_g7 = !near_nuc && (p_scaled <= panel_share);
            for (int32_t i = 0; i < 8; ++i) {
                if (use_g7 && gauss_weight[i] <= 0.0) continue;
                const double wt_i = use_g7 ? gauss_weight[i] : aim_flow_core_kweight[i];
                const int32_t n_sign = i == 7 ? 1 : 2;
                for (int32_t side = 0; side < n_sign; ++side) {
                    const double r = midpoint + (side == 0 ? -1.0 : 1.0) * halfwidth * aim_flow_core_node[i];
                    const double w = halfwidth * r * r * wt_i;
                    double xyz[3];
                    for (int32_t axis = 0; axis < 3; ++axis) xyz[axis] = center[axis] + r * normal[axis];
                    if (!aim_flow_sample_push(sample_vec, xyz, w)) {
                        stream->sink_status = AIM_ERR_NOMEM;
                        return 10;
                    }
                }
            }
        }
    }
    for (int32_t k = 0; k < AIM_FLOW_PROPERTIES; ++k) {
        stream->value[k] += total[k];
        stream->radial_error[k] = error[k];
    }
    return 0;
}

static int aim_flow_trace(const aim_flow_state *state, double y[AIM_FLOW_DIM], double cutoff,
                            double tolerance, aim_flow_stream *stream, aim_flow_sample_vec *sample_vec)
{
    double h = 0.02;
    double rho = NAN;
    double start_derivative[AIM_FLOW_DIM];
    if (!aim_flow_rhs_with_rho(state, y, start_derivative, &rho)) return !(rho > cutoff) || !isfinite(rho) ? 3 : 4;
    if (!(rho > cutoff) || !isfinite(rho)) return 3;
    int32_t stalls = 0;
    for (int32_t attempt = 0; attempt < 12000 && stream->parameter < 1000.0; ++attempt) {
        if (y[3] <= -200.0 && start_derivative[3] <= 0.0) {
            for (int32_t i = 0; i < AIM_FLOW_PROPERTIES; ++i) stream->value[i] += y[4 + i];
            return 0;
        }
        const double flow_speed = hypot(hypot(start_derivative[0], start_derivative[1]), start_derivative[2]);
        if (stream->parameter > 0.5 && flow_speed < 1e-6) {
            /* A trajectory that settles above cutoff at a non-attractor stationary set does not cover the exterior.
             * Mark it unresolved so the default wrapper can use its compatibility ray path. */
            return 8;
        }
        double fine[AIM_FLOW_DIM], coarse[AIM_FLOW_DIM], end_derivative[AIM_FLOW_DIM];
        double stage_xyz[6][3], stage_ljac[6];
        double end_rho = rho;
        if (!aim_flow_dopri_rho(state, y, start_derivative, h, fine, coarse, end_derivative,
                                  sample_vec ? stage_xyz : NULL, sample_vec ? stage_ljac : NULL, &end_rho)) {
            h *= 0.5;
        } else {
            double error = 0.0;
            for (int32_t i = 0; i < AIM_FLOW_DIM; ++i) {
                const double scale = tolerance * (1.0 + fmax(fabs(y[i]), fabs(fine[i])));
                error = fmax(error, fabs(coarse[i] - fine[i]) / scale);
            }
            const double end = (error <= 1.0) ? (isfinite(end_rho) ? end_rho : aim_flow_density(state, fine)) : rho;
            if (error <= 1.0 && end > rho * (1.0 + 1e-12)) {
                h *= 0.5;
                if (++stalls > 30) return 5;
                continue;
            }
            if (error <= 1.0) {
                if (end <= cutoff) {
                    const double end_tol = fmax(1e-7, fmin(2e-3, 100.0 * tolerance));
                    double lo = 0.0, hi = h;
                    for (int32_t it = 0; it < 64 && hi - lo > end_tol; ++it) {
                        const double mid = 0.5 * (lo + hi);
                        if (!aim_flow_dopri(state, y, start_derivative, mid, fine, NULL, NULL, NULL, NULL)) return 6;
                        if (aim_flow_density(state, fine) > cutoff) lo = mid;
                        else hi = mid;
                    }
                    const double h_end = 0.5 * (lo + hi);
                    if (!aim_flow_dopri(state, y, start_derivative, h_end, fine, NULL, end_derivative,
                                          sample_vec ? stage_xyz : NULL, sample_vec ? stage_ljac : NULL)) return 6;
                    if (sample_vec) {
                        int push_rc = 0;
                        aim_flow_push_trace_step(state, y, start_derivative, fine, end_derivative,
                                                   h_end, tolerance, stage_xyz, stage_ljac,
                                                   stream, sample_vec, &push_rc);
                        if (push_rc != 0) return push_rc;
                    }
                    for (int32_t i = 0; i < AIM_FLOW_PROPERTIES; ++i) stream->value[i] += fine[4 + i];
                    stream->parameter += h_end;
                    ++stream->steps;
                    return 0;
                }
                if (sample_vec) {
                    int push_rc = 0;
                    aim_flow_push_trace_step(state, y, start_derivative, fine, end_derivative,
                                               h, tolerance, stage_xyz, stage_ljac,
                                               stream, sample_vec, &push_rc);
                    if (push_rc != 0) return push_rc;
                }
                if (end >= rho && ++stalls > 30) return 5;
                if (end < rho) stalls = 0;
                rho = end;
                stream->parameter += h;
                ++stream->steps;
                memcpy(y, fine, sizeof(fine));
                memcpy(start_derivative, end_derivative, sizeof(start_derivative));
            }
            const double factor = error > 0.0 ? 0.88 * pow(error, -0.2) : 2.0;
            const double h_cap = (stream->parameter < 2.0) ? 0.30 : fmin(1.50, 0.30 + 0.25 * (stream->parameter - 2.0));
            h = fmin(h_cap, h * fmax(0.20, fmin(error > 1.0 ? 0.75 : 2.0, factor)));
        }
        if (!(h > 1e-9)) return 4;
    }
    return 7;
}

/* This deliberately recognizes only a one-centre spherical density. Every
 * AO primitive is then radial about the nucleus, so every orbital and the
 * scalar density (including EDF restoration) are exactly rotation invariant,
 * independent of the MO coefficients. Geometry alone is not a certificate. */
static int aim_flow_has_spherical_density(const aim_wfn *wfn, const double center[3])
{
    if (!wfn || !center || wfn->n_atoms != 1 || wfn->nao <= 0 || !wfn->atom_xyz ||
        !wfn->ao_term_off || !wfn->terms) return 0;
    for (int32_t axis = 0; axis < 3; ++axis) {
        if (center[axis] != wfn->atom_xyz[axis]) return 0;
    }
    const int32_t n_terms = wfn->ao_term_off[wfn->nao];
    if (n_terms <= 0) return 0;
    for (int32_t i = 0; i < n_terms; ++i) {
        const aim_prim_term *term = &wfn->terms[i];
        if (term->exp_xyz[0] != 0 || term->exp_xyz[1] != 0 || term->exp_xyz[2] != 0) return 0;
        for (int32_t axis = 0; axis < 3; ++axis) {
            if (term->center[axis] != center[axis]) return 0;
        }
    }
    if (wfn->n_edf < 0 || (wfn->n_edf > 0 && !wfn->edf_terms)) return 0;
    for (int32_t i = 0; i < wfn->n_edf; ++i) {
        const aim_edf_term *term = &wfn->edf_terms[i];
        if (term->exp_xyz[0] != 0 || term->exp_xyz[1] != 0 || term->exp_xyz[2] != 0) return 0;
        for (int32_t axis = 0; axis < 3; ++axis) {
            if (term->center[axis] != center[axis]) return 0;
        }
    }
    return 1;
}

static int aim_flow_integrate_spherical(const aim_wfn *wfn, const double center[3], const double origin[3],
                                          double beta, double cutoff, double step_tolerance,
                                          double population_tolerance, int32_t max_radial_panels,
                                          aim_basin_flow_result *result)
{
    const size_t nao = (size_t)wfn->nao;
    if (nao == 0 || nao > SIZE_MAX / (10u * sizeof(double)) ||
        (size_t)max_radial_panels > SIZE_MAX / sizeof(aim_flow_radial_panel)) return AIM_ERR_RANGE;
    double *scratch = (double *)malloc(10u * nao * sizeof(double));
    aim_flow_radial_panel *panels = (aim_flow_radial_panel *)malloc(
        (size_t)max_radial_panels * sizeof(*panels));
    if (!scratch || !panels) {
        free(scratch);
        free(panels);
        return AIM_ERR_NOMEM;
    }

    aim_flow_state state = {wfn, NULL, NULL, NULL, NULL, origin, scratch, 0};
    aim_flow_stream stream = {0};
    const double normal[3] = {0.0, 0.0, 1.0};
    double y[AIM_FLOW_DIM] = {center[0], center[1], center[2] + beta};
    double derivative[AIM_FLOW_DIM];
    int status = 0;
    if (!aim_flow_rhs(&state, y, derivative)) {
        status = 2;
    } else {
        stream.launch_outward = derivative[0] * normal[0] + derivative[1] * normal[1] + derivative[2] * normal[2];
        if (!(stream.launch_outward > 0.0)) {
            status = 2;
        } else {
            y[3] = log(beta * beta * stream.launch_outward);
            status = aim_flow_trace(&state, y, cutoff, step_tolerance, &stream, NULL);
            if (!status) {
                const double radial_tolerance = population_tolerance / (16.0 * AIM_PI);
                status = aim_flow_integrate_core(&state, center, normal, beta, radial_tolerance,
                                                    max_radial_panels, panels, &stream, NULL);
            }
        }
    }

    memset(result->estimated_error, 0, sizeof(result->estimated_error));
    memset(result->estimated_angular_error, 0, sizeof(result->estimated_angular_error));
    memset(result->estimated_radial_error, 0, sizeof(result->estimated_radial_error));
    result->N = 0.0;
    result->G = 0.0;
    result->K = 0.0;
    result->dipole[0] = result->dipole[1] = result->dipole[2] = 0.0;
    if (!status) {
        const double sphere = 4.0 * AIM_PI;
        result->N = sphere * stream.value[0];
        result->G = sphere * stream.value[4];
        result->K = sphere * stream.value[5];
        result->estimated_radial_error[0] = sphere * stream.radial_error[0];
        result->estimated_radial_error[4] = sphere * stream.radial_error[4];
        result->estimated_radial_error[5] = sphere * stream.radial_error[5];
        memcpy(result->estimated_error, result->estimated_radial_error, sizeof(result->estimated_error));
    }
    result->L = result->K - result->G;
    result->q = result->nuclear_charge - result->N;
    result->minimum_launch_outward = stream.launch_outward;
    result->maximum_flow_parameter = stream.parameter;
    result->n_streams = 1;
    result->n_flow_steps = stream.steps;
    result->n_failed_streams = status ? 1 : 0;
    result->n_angular_patches = 1;
    double max_scaled_error = 0.0;
    for (int32_t i = 0; i < AIM_FLOW_PROPERTIES; ++i) {
        const double value = i == 0 ? result->N : i == 4 ? result->G : i == 5 ? result->K : 0.0;
        const double error = result->estimated_error[i];
        const double scale = i == 0 ? 1.0 : fmax(1.0, fabs(value));
        max_scaled_error = fmax(max_scaled_error, error / scale);
    }
    result->converged = status == 0 && max_scaled_error <= population_tolerance;
    result->status = result->converged ? AIM_OK : AIM_ERR_CONVERGE;
    free(panels);
    free(scratch);
    return result->status;
}

static double aim_flow_angular_coordinate(double lo, double hi, int32_t node)
{
    return 0.5 * (lo + hi + (hi - lo) * aim_flow_angular_node[node]);
}

static int aim_flow_angular_nodes_resolved(double lo, double hi, double offset)
{
    double last = offset + lo;
    const double end = offset + hi;
    for (int32_t i = 0; i < AIM_FLOW_ANGULAR_ORDER; ++i) {
        const double next = offset + aim_flow_angular_coordinate(lo, hi, i);
        if (!(next > last && next < end)) return 0;
        last = next;
    }
    return 1;
}

static int aim_flow_patch_bisect(const aim_flow_patch *patch, int32_t axis,
                                   double rotation, double *midpoint)
{
    const double offset = axis == 1 ? rotation : 0.0;
    *midpoint = 0.5 * (patch->lo[axis] + patch->hi[axis]);
    return aim_flow_angular_nodes_resolved(patch->lo[axis], *midpoint, offset) &&
           aim_flow_angular_nodes_resolved(*midpoint, patch->hi[axis], offset);
}

static int aim_flow_patch_rank_compare(const void *left, const void *right)
{
    const aim_flow_patch_rank *a = (const aim_flow_patch_rank *)left;
    const aim_flow_patch_rank *b = (const aim_flow_patch_rank *)right;
    if (a->score != b->score) return a->score > b->score ? -1 : 1;
    return a->index < b->index ? -1 : a->index > b->index;
}

static int aim_flow_mirror_count(uint8_t axes)
{
    int count = 0;
    for (int32_t axis = 0; axis < 3; ++axis) {
        if (axes & (uint8_t)(1u << axis)) ++count;
    }
    return count;
}

static void aim_flow_eval_range(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    aim_flow_eval_job *job = (aim_flow_eval_job *)arg;
    const size_t scratch_elems = job->source
        ? (job->source->n_scratch > 0 ? (size_t)job->source->n_scratch : 1u)
        : ((size_t)job->wfn->nao > 0 && (size_t)job->wfn->nao <= SIZE_MAX / (10u * sizeof(double))
               ? 10u * (size_t)job->wfn->nao : 0u);
    if (scratch_elems == 0 || scratch_elems > SIZE_MAX / sizeof(double)) {
        for (aim_int i = begin; i < end; ++i) job->streams[i].status = 1;
        return;
    }
    double *scratch = (double *)malloc(scratch_elems * sizeof(double));
    if (!scratch) {
        for (aim_int i = begin; i < end; ++i) job->streams[i].status = 1;
        return;
    }
    double *kinetic_scratch = NULL;
    if (job->kinetic_eval) {
        const size_t k_elems = job->kinetic_n_scratch > 0 ? (size_t)job->kinetic_n_scratch : 1u;
        kinetic_scratch = (double *)malloc(k_elems * sizeof(double));
        if (!kinetic_scratch) {
            free(scratch);
            for (aim_int i = begin; i < end; ++i) job->streams[i].status = 1;
            return;
        }
    }
    if ((size_t)job->max_radial_panels > SIZE_MAX / sizeof(aim_flow_radial_panel)) {
        free(kinetic_scratch);
        free(scratch);
        for (aim_int i = begin; i < end; ++i) job->streams[i].status = 1;
        return;
    }
    aim_flow_radial_panel *radial_panels = (aim_flow_radial_panel *)malloc(
        (size_t)job->max_radial_panels * sizeof(*radial_panels));
    if (!radial_panels) {
        free(kinetic_scratch);
        free(scratch);
        for (aim_int i = begin; i < end; ++i) job->streams[i].status = 1;
        return;
    }
    aim_flow_state state = {job->wfn, job->source, job->kinetic_eval, job->kinetic_user, kinetic_scratch,
                              job->origin, scratch, job->mirror_axes};
    aim_flow_sample_vec ray_vec = {NULL, NULL, 0, 0};
    aim_flow_sample_vec sym_vec = {NULL, NULL, 0, 0};
    const int32_t n_mirror = aim_flow_mirror_count(job->mirror_axes);
    const size_t rays_per_patch = AIM_FLOW_ANGULAR_ORDER * AIM_FLOW_ANGULAR_ORDER;
    for (aim_int index = begin; index < end; ++index) {
        aim_flow_stream *stream = &job->streams[index];
        const aim_flow_patch *patch = &job->patches[job->indices[(size_t)index / rays_per_patch]];
        const size_t q = (size_t)index % rays_per_patch;
        const int32_t polar_node = (int32_t)(q / AIM_FLOW_ANGULAR_ORDER);
        const int32_t azimuth_node = (int32_t)(q % AIM_FLOW_ANGULAR_ORDER);
        const double t = aim_flow_angular_coordinate(patch->lo[0], patch->hi[0], polar_node);
        const double phi = job->rotation +
            aim_flow_angular_coordinate(patch->lo[1], patch->hi[1], azimuth_node);
        const double t2 = t * t, t4 = t2 * t2;
        const double z = 2.0 * t4 - 1.0;
        const double r = 2.0 * t2 * sqrt(1.0 - t4);
        const double x = r * cos(phi), y = r * sin(phi);
        double normal[3];
        for (int32_t k = 0; k < 3; ++k) {
            normal[k] = z * job->pole[k] + x * job->right[k] + y * job->up[k];
        }
        double flow_y[AIM_FLOW_DIM] = {0.0};
        double derivative[AIM_FLOW_DIM];
        for (int32_t j = 0; j < 3; ++j) flow_y[j] = job->center[j] + job->beta * normal[j];
        if (!aim_flow_rhs(&state, flow_y, derivative)) { stream->status = 2; continue; }
        for (int32_t j = 0; j < 3; ++j) stream->launch_outward += derivative[j] * normal[j];
        if (!(stream->launch_outward > 0.0)) { stream->status = 2; continue; }
        flow_y[3] = log(job->beta * job->beta * stream->launch_outward);
        const int do_collect = (job->collect_samples != 0 && n_mirror == 0);
        aim_flow_sample_vec *active_vec = do_collect ? &stream->samples : (job->sample_sink ? &ray_vec : NULL);
        if (active_vec) active_vec->len = 0;
        stream->status = aim_flow_trace(&state, flow_y, job->cutoff, job->step_tolerance, stream, active_vec);
        if (!stream->status) {
            stream->status = aim_flow_integrate_core(&state, job->center, normal, job->beta,
                                                        job->radial_tolerance, job->max_radial_panels,
                                                        radial_panels, stream, active_vec);
            if (stream->status) continue;
            const double angular_jacobian = 8.0 * t * t2;
            for (int32_t m = 0; m < AIM_FLOW_PROPERTIES; ++m) {
                stream->value[m] *= angular_jacobian;
                stream->radial_error[m] *= angular_jacobian;
            }
            if (do_collect && stream->samples.len > 0) {
                const double base_measure = 0.25 * (patch->hi[0] - patch->lo[0]) * (patch->hi[1] - patch->lo[1]);
                const double ray_unit_w = base_measure * aim_flow_angular_k[polar_node] *
                                          aim_flow_angular_k[azimuth_node] * angular_jacobian;
                for (size_t u = 0; u < stream->samples.len; ++u) stream->samples.wts[u] *= ray_unit_w;
            } else if (job->sample_sink && ray_vec.len > 0) {
                const double base_measure = 0.25 * (patch->hi[0] - patch->lo[0]) * (patch->hi[1] - patch->lo[1]);
                const double ray_unit_w = base_measure * aim_flow_angular_k[polar_node] *
                                          aim_flow_angular_k[azimuth_node] * angular_jacobian;
                for (size_t u = 0; u < ray_vec.len; ++u) ray_vec.wts[u] *= ray_unit_w;
                if (n_mirror == 0) {
                    int32_t rc = job->sample_sink(job->basin_idx, job->atom_idx, tid, (aim_int)ray_vec.len,
                                                  ray_vec.xyz, ray_vec.wts, job->sample_user);
                    if (rc != AIM_OK) stream->sink_status = rc;
                } else {
                    const uint32_t n_images = 1u << (uint32_t)n_mirror;
                    int32_t mir_axes[3] = {0, 0, 0};
                    int32_t mi = 0;
                    for (int32_t ax = 0; ax < 3; ++ax) {
                        if (job->mirror_axes & (uint8_t)(1u << ax)) mir_axes[mi++] = ax;
                    }
                    sym_vec.len = 0;
                    for (uint32_t mask = 0; mask < n_images; ++mask) {
                        for (size_t u = 0; u < ray_vec.len; ++u) {
                            double pt[3] = {ray_vec.xyz[3u * u + 0u], ray_vec.xyz[3u * u + 1u], ray_vec.xyz[3u * u + 2u]};
                            for (int32_t m = 0; m < n_mirror; ++m) {
                                if (mask & (1u << (uint32_t)m)) {
                                    const int32_t ax = mir_axes[m];
                                    const double sym_c = job->wfn ? job->wfn->bk_signed_permutation_center[ax] : 0.0;
                                    pt[ax] = 2.0 * sym_c - pt[ax];
                                }
                            }
                            if (!aim_flow_sample_push(&sym_vec, pt, ray_vec.wts[u])) {
                                stream->sink_status = AIM_ERR_NOMEM;
                                break;
                            }
                        }
                        if (stream->sink_status != AIM_OK) break;
                    }
                    if (stream->sink_status == AIM_OK && sym_vec.len > 0) {
                        int32_t rc = job->sample_sink(job->basin_idx, job->atom_idx, tid, (aim_int)sym_vec.len,
                                                      sym_vec.xyz, sym_vec.wts, job->sample_user);
                        if (rc != AIM_OK) stream->sink_status = rc;
                    }
                }
            }
        }
    }
    free(sym_vec.xyz);
    free(sym_vec.wts);
    free(ray_vec.xyz);
    free(ray_vec.wts);
    free(radial_panels);
    free(kinetic_scratch);
    free(scratch);
}

static int aim_flow_evaluate_patches_ext(aim_ctx *ctx, const aim_wfn *wfn,
                                           const aim_density_source *source,
                                           const double center[3], const double origin[3], double beta,
                                           double rotation, const double chart_direction[3], double cutoff,
                                           double step_tolerance, double radial_tolerance, int32_t max_radial_panels,
                                           uint8_t mirror_axes, int32_t basin_idx, int32_t atom_idx,
                                           aim_flow_sample_sink_fn sample_sink, void *sample_user,
                                           int32_t collect_samples,
                                           aim_flow_patch *patches, size_t patch_count, const size_t *indices,
                                           double counts[4])
{
    const size_t rays_per_patch = AIM_FLOW_ANGULAR_ORDER * AIM_FLOW_ANGULAR_ORDER;
    if (patch_count > SIZE_MAX / rays_per_patch) return AIM_ERR_RANGE;
    const size_t stream_count = patch_count * rays_per_patch;
    aim_flow_stream *streams = (aim_flow_stream *)calloc(stream_count, sizeof(*streams));
    if (!streams) return AIM_ERR_NOMEM;

    double norm = hypot(hypot(chart_direction[0], chart_direction[1]), chart_direction[2]);
    if (!(norm > 0.0) || !isfinite(norm)) { free(streams); return AIM_ERR_ARG; }
    aim_flow_eval_job job;
    memset(&job, 0, sizeof(job));
    job.wfn = wfn; job.source = source;
    if (ctx && source && source != &ctx->guide) {
        job.kinetic_eval = ctx->kinetic_eval;
        job.kinetic_user = ctx->kinetic_user;
        job.kinetic_n_scratch = ctx->kinetic_n_scratch;
    }
    job.center = center; job.origin = origin; job.beta = beta;
    job.rotation = rotation; job.cutoff = cutoff; job.step_tolerance = step_tolerance;
    job.radial_tolerance = radial_tolerance;
    job.mirror_axes = mirror_axes;
    job.basin_idx = basin_idx;
    job.atom_idx = atom_idx;
    job.sample_sink = sample_sink;
    job.sample_user = sample_user;
    job.collect_samples = collect_samples;
    job.max_radial_panels = max_radial_panels;
    job.patches = patches; job.indices = indices; job.patch_count = patch_count; job.streams = streams;
    const int32_t n_mirror = aim_flow_mirror_count(mirror_axes);
    if (n_mirror > 2 || (mirror_axes & ~7u) != 0u) { free(streams); return AIM_ERR_ARG; }
    for (int32_t k = 0; k < 3; ++k) job.pole[k] = -chart_direction[k] / norm;
    if (n_mirror == 1) {
        const int32_t normal_axis = (mirror_axes & 1u) ? 0 : (mirror_axes & 2u) ? 1 : 2;
        double normal[3] = {0.0, 0.0, 0.0};
        normal[normal_axis] = 1.0;
        const double dot = job.pole[normal_axis];
        double up_norm = 0.0;
        for (int32_t k = 0; k < 3; ++k) {
            job.up[k] = normal[k] - dot * job.pole[k];
            up_norm += job.up[k] * job.up[k];
        }
        up_norm = sqrt(up_norm);
        if (!(up_norm > 1e-12)) { free(streams); return AIM_ERR_ARG; }
        for (int32_t k = 0; k < 3; ++k) job.up[k] /= up_norm;
        job.right[0] = job.up[1] * job.pole[2] - job.up[2] * job.pole[1];
        job.right[1] = job.up[2] * job.pole[0] - job.up[0] * job.pole[2];
        job.right[2] = job.up[0] * job.pole[1] - job.up[1] * job.pole[0];
        job.up[0] = job.pole[1] * job.right[2] - job.pole[2] * job.right[1];
        job.up[1] = job.pole[2] * job.right[0] - job.pole[0] * job.right[2];
        job.up[2] = job.pole[0] * job.right[1] - job.pole[1] * job.right[0];
    } else if (n_mirror == 2) {
        int32_t first = -1, second = -1;
        for (int32_t k = 0; k < 3; ++k) {
            if (!(mirror_axes & (uint8_t)(1u << k))) continue;
            if (first < 0) first = k;
            else second = k;
        }
        const int32_t intersection = 3 - first - second;
        if (fabs(job.pole[first]) > 1e-10 || fabs(job.pole[second]) > 1e-10 ||
            fabs(job.pole[intersection]) < 1.0 - 1e-10) { free(streams); return AIM_ERR_ARG; }
        job.right[second] = 1.0;
        job.up[0] = job.pole[1] * job.right[2] - job.pole[2] * job.right[1];
        job.up[1] = job.pole[2] * job.right[0] - job.pole[0] * job.right[2];
        job.up[2] = job.pole[0] * job.right[1] - job.pole[1] * job.right[0];
    } else {
        int32_t axis = 0;
        if (fabs(job.pole[1]) < fabs(job.pole[axis])) axis = 1;
        if (fabs(job.pole[2]) < fabs(job.pole[axis])) axis = 2;
        double right_norm = 0.0;
        for (int32_t k = 0; k < 3; ++k) {
            job.right[k] = (k == axis ? 1.0 : 0.0) - job.pole[axis] * job.pole[k];
            right_norm += job.right[k] * job.right[k];
        }
        right_norm = sqrt(right_norm);
        for (int32_t k = 0; k < 3; ++k) job.right[k] /= right_norm;
        job.up[0] = job.pole[1] * job.right[2] - job.pole[2] * job.right[1];
        job.up[1] = job.pole[2] * job.right[0] - job.pole[0] * job.right[2];
        job.up[2] = job.pole[0] * job.right[1] - job.pole[1] * job.right[0];
    }

    aim_parallel_for(ctx, (aim_int)stream_count, aim_flow_eval_range, &job);
    int32_t sink_err = AIM_OK;
    for (size_t i = 0; i < stream_count; ++i) {
        if (streams[i].sink_status != AIM_OK) { sink_err = streams[i].sink_status; break; }
    }
    if (sink_err != AIM_OK) {
        for (size_t s = 0; s < stream_count; ++s) {
            free(streams[s].samples.xyz);
            free(streams[s].samples.wts);
        }
        free(streams);
        return sink_err;
    }
    if (sample_sink) {
        for (size_t s = 0; s < stream_count; ++s) {
            free(streams[s].samples.xyz);
            free(streams[s].samples.wts);
        }
        free(streams);
        return AIM_OK;
    }
    const int32_t do_cache = (collect_samples != 0 && n_mirror == 0);
    for (size_t i = 0; i < patch_count; ++i) {
        aim_flow_patch *patch = &patches[indices[i]];
        free(patch->sample_xyz);
        free(patch->sample_wts);
        patch->sample_xyz = NULL;
        patch->sample_wts = NULL;
        patch->sample_len = 0;
        patch->samples_cached = 0;
        double embedded[2][AIM_FLOW_PROPERTIES] = {{0.0}};
        const double sector_weight = (double)(1u << n_mirror);
        const double measure = sector_weight * 0.25 * (patch->hi[0] - patch->lo[0]) *
                               (patch->hi[1] - patch->lo[1]);
        patch->failed = 0;
        memset(patch->value, 0, sizeof(patch->value));
        memset(patch->radial_error, 0, sizeof(patch->radial_error));
        size_t tot_cached = 0;
        for (int32_t j = 0; j < AIM_FLOW_ANGULAR_ORDER; ++j) {
            for (int32_t k = 0; k < AIM_FLOW_ANGULAR_ORDER; ++k) {
                const aim_flow_stream *stream = &streams[rays_per_patch * i +
                    (size_t)AIM_FLOW_ANGULAR_ORDER * (size_t)j + (size_t)k];
                ++counts[0];
                counts[1] += stream->steps;
                counts[2] = fmin(counts[2], stream->launch_outward);
                counts[3] = fmax(counts[3], stream->parameter);
                if (stream->status) { ++patch->failed; continue; }
                tot_cached += stream->samples.len;
                const double kw_j = aim_flow_angular_k[j];
                const double kw_k = aim_flow_angular_k[k];
                for (int32_t m = 0; m < AIM_FLOW_PROPERTIES; ++m) {
                    patch->value[m] += measure * kw_j * kw_k * stream->value[m];
                    patch->radial_error[m] += measure * kw_j * kw_k * stream->radial_error[m];
                    embedded[0][m] += measure * aim_flow_angular_g[j] * kw_k * stream->value[m];
                    embedded[1][m] += measure * kw_j * aim_flow_angular_g[k] * stream->value[m];
                }
            }
        }
        if (do_cache) {
            if (tot_cached == 0) {
                patch->samples_cached = 1;
            } else {
                double *px = (double *)malloc(3u * tot_cached * sizeof(double));
                double *pw = (double *)malloc(tot_cached * sizeof(double));
                if (px && pw) {
                    size_t pos = 0;
                    for (size_t q = 0; q < rays_per_patch; ++q) {
                        const aim_flow_stream *stream = &streams[rays_per_patch * i + q];
                        if (!stream->status && stream->samples.len > 0) {
                            memcpy(px + 3u * pos, stream->samples.xyz, 3u * stream->samples.len * sizeof(double));
                            memcpy(pw + pos, stream->samples.wts, stream->samples.len * sizeof(double));
                            pos += stream->samples.len;
                        }
                    }
                    patch->sample_xyz = px;
                    patch->sample_wts = pw;
                    patch->sample_len = pos;
                    patch->samples_cached = 1;
                } else {
                    free(px);
                    free(pw);
                }
            }
        }
        for (size_t q = 0; q < rays_per_patch; ++q) {
            aim_flow_stream *stream = &streams[rays_per_patch * i + q];
            free(stream->samples.xyz);
            free(stream->samples.wts);
            stream->samples.xyz = NULL;
            stream->samples.wts = NULL;
        }
        for (int32_t d = 0; d < 2; ++d) {
            for (int32_t m = 0; m < AIM_FLOW_PROPERTIES; ++m) {
                patch->error[d][m] = fabs(patch->value[m] - embedded[d][m]);
            }
        }
    }
    free(streams);
    return AIM_OK;
}

static int aim_flow_evaluate_patches(aim_ctx *ctx, const aim_wfn *wfn,
                                       const aim_density_source *source,
                                       const double center[3], const double origin[3], double beta,
                                       double rotation, const double chart_direction[3], double cutoff,
                                       double step_tolerance, double radial_tolerance, int32_t max_radial_panels,
                                       uint8_t mirror_axes, int32_t basin_idx, int32_t atom_idx,
                                       aim_flow_sample_sink_fn sample_sink, void *sample_user,
                                       aim_flow_patch *patches, size_t patch_count, const size_t *indices,
                                       double counts[4])
{
    return aim_flow_evaluate_patches_ext(ctx, wfn, source, center, origin, beta, rotation, chart_direction,
                                           cutoff, step_tolerance, radial_tolerance, max_radial_panels,
                                           mirror_axes, basin_idx, atom_idx, sample_sink, sample_user, 0,
                                           patches, patch_count, indices, counts);
}

static void aim_flow_init_uniform_patches(int32_t initial_polar_patches, int32_t initial_azimuth_patches,
                                            uint8_t mirror_axes, aim_flow_patch *patches, size_t *patch_count_out)
{
    const int32_t n_mirror = aim_flow_mirror_count(mirror_axes);
    const int32_t initial_count = initial_polar_patches * initial_azimuth_patches;
    const double phi_span = AIM_TWO_PI / (double)(1 << n_mirror);
    for (int32_t i = 0; i < initial_count; ++i) {
        aim_flow_patch *patch = &patches[i];
        memset(patch, 0, sizeof(*patch));
        patch->lo[0] = (double)(i / initial_azimuth_patches) / initial_polar_patches;
        patch->hi[0] = (double)(i / initial_azimuth_patches + 1) / initial_polar_patches;
        patch->lo[1] = phi_span * (double)(i % initial_azimuth_patches) / initial_azimuth_patches;
        patch->hi[1] = phi_span * (double)(i % initial_azimuth_patches + 1) / initial_azimuth_patches;
    }
    *patch_count_out = (size_t)initial_count;
}

static void aim_flow_tally_patches(const aim_flow_patch *patches, size_t patch_count, int32_t n_props,
                                     aim_flow_patch_rank *rank,
                                     double value[AIM_FLOW_PROPERTIES], double error[AIM_FLOW_PROPERTIES],
                                     double angular_error[AIM_FLOW_PROPERTIES],
                                     double radial_error[AIM_FLOW_PROPERTIES],
                                     int32_t *failed_out, double *max_scaled_error_out,
                                     double *max_scaled_radial_error_out)
{
    memset(value, 0, AIM_FLOW_PROPERTIES * sizeof(double));
    memset(error, 0, AIM_FLOW_PROPERTIES * sizeof(double));
    memset(angular_error, 0, AIM_FLOW_PROPERTIES * sizeof(double));
    memset(radial_error, 0, AIM_FLOW_PROPERTIES * sizeof(double));
    int32_t failed = 0;
    for (size_t i = 0; i < patch_count; ++i) {
        const aim_flow_patch *patch = &patches[i];
        failed += patch->failed;
        for (int32_t m = 0; m < AIM_FLOW_PROPERTIES; ++m) {
            value[m] += patch->value[m];
            angular_error[m] += patch->error[0][m] + patch->error[1][m];
            radial_error[m] += patch->radial_error[m];
            error[m] += patch->error[0][m] + patch->error[1][m] + patch->radial_error[m];
        }
    }
    for (size_t i = 0; i < patch_count; ++i) {
        const aim_flow_patch *patch = &patches[i];
        double score = 0.0;
        for (int32_t m = 0; m < n_props; ++m) {
            const double scale = m == 0 ? 1.0 : fmax(1.0, fabs(value[m]));
            score = fmax(score, (patch->error[0][m] + patch->error[1][m] + patch->radial_error[m]) / scale);
        }
        rank[i] = (aim_flow_patch_rank){patch->failed ? DBL_MAX : score, i};
    }
    double max_err = 0.0, max_rad = 0.0;
    for (int32_t m = 0; m < n_props; ++m) {
        const double scale = m == 0 ? 1.0 : fmax(1.0, fabs(value[m]));
        max_err = fmax(max_err, error[m] / scale);
        max_rad = fmax(max_rad, radial_error[m] / scale);
    }
    *failed_out = failed;
    *max_scaled_error_out = max_err;
    *max_scaled_radial_error_out = max_rad;
}

static int aim_flow_split_patches(aim_flow_patch *patches, aim_flow_patch_rank *rank,
                                    size_t *patch_count_io, size_t max_patches, int32_t n_props,
                                    const double value[AIM_FLOW_PROPERTIES],
                                    size_t indices[2 * AIM_FLOW_REFINE_BATCH], size_t *batch_out)
{
    const double min_split_span = 1e-11;
    size_t patch_count = *patch_count_io;
    qsort(rank, patch_count, sizeof(*rank), aim_flow_patch_rank_compare);
    size_t max_batch = max_patches - patch_count;
    if (max_batch > AIM_FLOW_REFINE_BATCH) max_batch = AIM_FLOW_REFINE_BATCH;
    size_t chosen_idx[AIM_FLOW_REFINE_BATCH];
    int32_t split_axis[AIM_FLOW_REFINE_BATCH];
    double midpoint[AIM_FLOW_REFINE_BATCH];
    size_t actual_batch = 0;
    for (size_t r = 0; r < patch_count && actual_batch < max_batch; ++r) {
        const aim_flow_patch *patch = &patches[rank[r].index];
        if (!patch->failed && rank[r].score <= 0.0) continue;
        double axis_score[2] = {0.0, 0.0};
        for (int32_t m = 0; m < n_props; ++m) {
            const double scale = m == 0 ? 1.0 : fmax(1.0, fabs(value[m]));
            axis_score[0] = fmax(axis_score[0], patch->error[0][m] / scale);
            axis_score[1] = fmax(axis_score[1], patch->error[1][m] / scale);
        }
        int32_t ax0 = axis_score[1] > axis_score[0] ? 1 : 0;
        int32_t ax1 = 1 - ax0;
        double mid = 0.0;
        int32_t ax = ax0;
        if ((patch->hi[ax0] - patch->lo[ax0]) > min_split_span &&
            aim_flow_patch_bisect(patch, ax0, 0.0, &mid)) {
            ax = ax0;
        } else if ((patch->hi[ax1] - patch->lo[ax1]) > min_split_span &&
                   aim_flow_patch_bisect(patch, ax1, 0.0, &mid)) {
            ax = ax1;
        } else {
            continue;
        }
        chosen_idx[actual_batch] = rank[r].index;
        split_axis[actual_batch] = ax;
        midpoint[actual_batch] = mid;
        ++actual_batch;
    }
    if (actual_batch == 0u) {
        *batch_out = 0u;
        return AIM_ERR_CONVERGE;
    }
    for (size_t k = 0; k < actual_batch; ++k) {
        const size_t index = chosen_idx[k];
        aim_flow_patch *left = &patches[index];
        aim_flow_patch *right = &patches[patch_count + k];
        free(left->sample_xyz);
        free(left->sample_wts);
        left->sample_xyz = NULL;
        left->sample_wts = NULL;
        left->sample_len = 0;
        left->samples_cached = 0;
        *right = *left;
        const int32_t axis = split_axis[k];
        right->lo[axis] = left->hi[axis] = midpoint[k];
        indices[2 * k] = index;
        indices[2 * k + 1] = patch_count + k;
    }
    *patch_count_io = patch_count + actual_batch;
    *batch_out = actual_batch;
    return AIM_OK;
}

/* Pre-adapt the initial angular patch mesh on ctx->guide before evaluating exact streams. */
static void aim_flow_guide_prerefine(aim_ctx *ctx, const double center[3], const double origin[3],
                                       double beta, const double chart[3], double cutoff,
                                       double step_tolerance, double population_tolerance,
                                       int32_t initial_polar_patches, int32_t initial_azimuth_patches,
                                       int32_t max_patches, int32_t max_radial_panels, uint8_t mirror_axes,
                                       aim_flow_patch *patches, aim_flow_patch_rank *rank,
                                       size_t *patch_count_io)
{
    const size_t initial_count = (size_t)(initial_polar_patches * initial_azimuth_patches);
    size_t cap = (size_t)initial_count * 4u;
    if (cap > (size_t)max_patches / 4u) cap = (size_t)max_patches / 4u;
    if (*patch_count_io >= cap || cap == 0u) return;
    const double guide_tol = fmax(population_tolerance * 20.0, 1e-3);
    const double guide_step = fmax(step_tolerance, 1e-4);
    const double guide_radial = fmax(population_tolerance / (16.0 * AIM_PI), guide_tol / (16.0 * AIM_PI));
    const int32_t guide_radial_panels = max_radial_panels > 128 ? 128 : max_radial_panels;
    size_t *init_indices = (size_t *)malloc(cap * sizeof(size_t));
    if (!init_indices) return;
    for (size_t i = 0; i < *patch_count_io; ++i) init_indices[i] = i;
    double gcounts[4] = {0.0, 0.0, 1.0, 0.0};
    int status = aim_flow_evaluate_patches(ctx, NULL, &ctx->guide, center, origin, beta, 0.0, chart,
                                             cutoff, guide_step, guide_radial, guide_radial_panels,
                                             mirror_axes, 0, -1, NULL, NULL,
                                             patches, *patch_count_io, init_indices, gcounts);
    free(init_indices);
    while (status == AIM_OK) {
        double value[AIM_FLOW_PROPERTIES], error[AIM_FLOW_PROPERTIES];
        double angular_error[AIM_FLOW_PROPERTIES], radial_error[AIM_FLOW_PROPERTIES];
        int32_t failed = 0;
        double max_err = 0.0, max_rad = 0.0;
        aim_flow_tally_patches(patches, *patch_count_io, 4, rank, value, error, angular_error,
                                 radial_error, &failed, &max_err, &max_rad);
        if (failed || max_err <= guide_tol || *patch_count_io >= cap) {
            if (failed) aim_flow_init_uniform_patches(initial_polar_patches, initial_azimuth_patches,
                                                        mirror_axes, patches, patch_count_io);
            return;
        }
        size_t indices[2 * AIM_FLOW_REFINE_BATCH];
        size_t batch = 0;
        status = aim_flow_split_patches(patches, rank, patch_count_io, cap, 4, value, indices, &batch);
        if (status != AIM_OK) break;
        status = aim_flow_evaluate_patches(ctx, NULL, &ctx->guide, center, origin, beta, 0.0, chart,
                                             cutoff, guide_step, guide_radial, guide_radial_panels,
                                             mirror_axes, 0, -1, NULL, NULL,
                                             patches, 2u * batch, indices, gcounts);
    }
    aim_flow_init_uniform_patches(initial_polar_patches, initial_azimuth_patches, mirror_axes,
                                    patches, patch_count_io);
}

static int aim_flow_integrate_one(aim_ctx *ctx, const aim_wfn *wfn,
                                    const aim_density_source *source,
                                    const double center[3], const double origin[3], double beta,
                                    const double chart_direction[3], double cutoff, double step_tolerance,
                                    double population_tolerance, int32_t max_patches, int32_t max_radial_panels,
                                    uint8_t mirror_axes, int32_t basin_idx, int32_t n_attractors,
                                    aim_flow_sample_sink_fn sample_sink, void *sample_user,
                                    aim_basin_flow_result *result)
{
    const int32_t n_mirror = aim_flow_mirror_count(mirror_axes);
    if (n_mirror > 2 || (mirror_axes & ~7u) != 0u) return AIM_ERR_ARG;
    const int32_t sym_div = 1 << n_mirror;
    const int32_t initial_polar_patches = (result->atom_index < 0)
        ? (population_tolerance >= 5e-3 ? 16 : 32)
        : (population_tolerance >= 5e-4 ? 2 : 4);
    const int32_t base_azimuth_patches = (result->atom_index < 0 || population_tolerance < 5e-4) ? 8 : 4;
    const int32_t initial_azimuth_patches = base_azimuth_patches / sym_div;
    const int32_t initial_count = initial_polar_patches * initial_azimuth_patches;
    if (max_patches < 1 || max_patches > 65536 || !(beta > 0.0) || !(cutoff > 0.0) ||
        !(step_tolerance > 0.0) || !(population_tolerance > 0.0)) return AIM_ERR_ARG;
    if (max_patches < initial_count) return AIM_ERR_CONVERGE;
    if (!source && !sample_sink && result->atom_index == 0 && aim_flow_has_spherical_density(wfn, center) &&
        origin[0] == center[0] && origin[1] == center[1] && origin[2] == center[2]) {
        return aim_flow_integrate_spherical(wfn, center, origin, beta, cutoff, step_tolerance,
                                               population_tolerance, max_radial_panels, result);
    }
    aim_flow_patch *patches = (aim_flow_patch *)calloc((size_t)max_patches, sizeof(*patches));
    aim_flow_patch_rank *rank = (aim_flow_patch_rank *)calloc((size_t)max_patches, sizeof(*rank));
    size_t *work_indices = (size_t *)malloc((size_t)max_patches * sizeof(*work_indices));
    if (!patches || !rank || !work_indices) {
        free(patches); free(rank); free(work_indices);
        return AIM_ERR_NOMEM;
    }
    size_t patch_count = 0;
    aim_flow_init_uniform_patches(initial_polar_patches, initial_azimuth_patches, mirror_axes, patches, &patch_count);
    double counts[4] = {0.0, 0.0, 1.0, 0.0};
    double radial_tolerance = population_tolerance / (16.0 * AIM_PI);
    double chart[3] = {chart_direction[0], chart_direction[1], chart_direction[2]};
    if (n_mirror == 1) {
        const int32_t axis = (mirror_axes & 1u) ? 0 : (mirror_axes & 2u) ? 1 : 2;
        chart[axis] = 0.0;
    } else if (n_mirror == 2) {
        for (int32_t axis = 0; axis < 3; ++axis) {
            if (mirror_axes & (uint8_t)(1u << axis)) chart[axis] = 0.0;
        }
    }
    if (n_mirror > 0) {
        double norm2 = chart[0] * chart[0] + chart[1] * chart[1] + chart[2] * chart[2];
        if (!(norm2 > 1e-24) && n_mirror == 1) {
            const int32_t normal_axis = (mirror_axes & 1u) ? 0 : (mirror_axes & 2u) ? 1 : 2;
            const int32_t axis = (normal_axis + 1) % 3;
            chart[axis] = 1.0;
            norm2 = 1.0;
        } else if (!(norm2 > 1e-24) && n_mirror == 2) {
            for (int32_t axis = 0; axis < 3; ++axis) {
                if (!(mirror_axes & (uint8_t)(1u << axis))) { chart[axis] = 1.0; norm2 = 1.0; break; }
            }
        }
        const double norm = sqrt(norm2);
        if (!(norm > 1e-12)) { free(work_indices); free(rank); free(patches); return AIM_ERR_ARG; }
        for (int32_t axis = 0; axis < 3; ++axis) chart[axis] /= norm;
    }
    if (ctx && ctx->has_guide && ctx->guide.eval && max_patches >= 4 * initial_count) {
        aim_flow_guide_prerefine(ctx, center, origin, beta, chart, cutoff, step_tolerance,
                                   population_tolerance, initial_polar_patches, initial_azimuth_patches,
                                   max_patches, max_radial_panels, mirror_axes, patches, rank, &patch_count);
    }
    const double b_scale = (n_attractors > 0) ? (double)n_attractors : 1.0;
    const double b_base = (double)basin_idx / b_scale;
    const double b_span = 1.0 / b_scale;
    const int32_t do_cache = (sample_sink != NULL && n_mirror == 0);
    if (ctx && ctx->progress_fn) {
        char dbuf[96];
        (void)snprintf(dbuf, sizeof(dbuf), "basin %d/%d (%zu/%d patches)",
                       (int)(basin_idx + 1), (int)n_attractors, patch_count, (int)max_patches);
        aim_report_progress(ctx, "basins", b_base + 0.02 * b_span, basin_idx, n_attractors, dbuf);
    }
    for (size_t i = 0; i < patch_count; ++i) work_indices[i] = i;
    int status = aim_flow_evaluate_patches_ext(ctx, wfn, source, center, origin, beta, 0.0, chart,
                                                   cutoff, step_tolerance, radial_tolerance, max_radial_panels,
                                                   mirror_axes, basin_idx, result->atom_index, NULL, NULL,
                                                   do_cache, patches, patch_count, work_indices, counts);
    const int32_t has_kinetic = !source || (ctx && ctx->kinetic_eval);
    const int32_t n_props = has_kinetic ? AIM_FLOW_PROPERTIES : 4;
    double value[AIM_FLOW_PROPERTIES] = {0.0};
    double error[AIM_FLOW_PROPERTIES] = {0.0};
    double angular_error[AIM_FLOW_PROPERTIES] = {0.0};
    double radial_error[AIM_FLOW_PROPERTIES] = {0.0};
    int32_t failed = 0;
    while (status == AIM_OK) {
        double max_scaled_error = 0.0;
        double max_scaled_radial_error = 0.0;
        aim_flow_tally_patches(patches, patch_count, n_props, rank, value, error, angular_error,
                                 radial_error, &failed, &max_scaled_error, &max_scaled_radial_error);
        if (ctx && ctx->progress_fn) {
            char dbuf[96];
            double in_f = 0.08 + 0.88 * ((double)patch_count / (double)max_patches);
            if (in_f > 0.96) in_f = 0.96;
            (void)snprintf(dbuf, sizeof(dbuf), "basin %d/%d %zu/%d patches (err %.1e)",
                           (int)(basin_idx + 1), (int)n_attractors, patch_count, (int)max_patches,
                           max_scaled_error);
            aim_report_progress(ctx, "basins", b_base + in_f * b_span, basin_idx, n_attractors, dbuf);
        }
        const size_t active_streams = patch_count * (size_t)AIM_FLOW_ANGULAR_ORDER *
                                      (size_t)AIM_FLOW_ANGULAR_ORDER;
        /* A broad set of failed trajectories signals that this angular chart is resolving a singular saddle
         * structure, not a small quadrature tail. Stop before refining the same unresolved chart toward thousands
         * of patches; the default wrapper can then select its explicitly flagged ray fallback. */
        if (patch_count >= 128 && failed >= 64 && (size_t)failed * 100u >= 2u * active_streams) {
            status = AIM_ERR_CONVERGE;
            break;
        }
        /* The radial error is integrated over the whole beta sphere. If this aggregate budget is too large,
         * tighten every stream's embedded GK15/G7 target and reevaluate the current angular mesh before refining it. */
        if (!failed && max_scaled_radial_error > 0.25 * population_tolerance && radial_tolerance > DBL_MIN * 16.0) {
            radial_tolerance *= 0.2;
            for (size_t i = 0; i < patch_count; ++i) work_indices[i] = i;
            status = aim_flow_evaluate_patches_ext(ctx, wfn, source, center, origin, beta, 0.0, chart,
                                                       cutoff, step_tolerance, radial_tolerance, max_radial_panels,
                                                       mirror_axes, basin_idx, result->atom_index, NULL, NULL,
                                                       do_cache, patches, patch_count, work_indices, counts);
            continue;
        }
        if (!failed && max_scaled_error <= population_tolerance) break;
        if (patch_count == (size_t)max_patches) { status = AIM_ERR_CONVERGE; break; }
        size_t indices[2 * AIM_FLOW_REFINE_BATCH];
        size_t batch = 0;
        status = aim_flow_split_patches(patches, rank, &patch_count, (size_t)max_patches, n_props,
                                          value, indices, &batch);
        if (status != AIM_OK) break;
        status = aim_flow_evaluate_patches_ext(ctx, wfn, source, center, origin, beta, 0.0, chart,
                                                   cutoff, step_tolerance, radial_tolerance, max_radial_panels,
                                                   mirror_axes, basin_idx, result->atom_index, NULL, NULL,
                                                   do_cache, patches, 2 * batch, indices, counts);
    }
    if (sample_sink && (status == AIM_OK || status == AIM_ERR_CONVERGE)) {
        int all_cached = do_cache;
        if (all_cached) {
            for (size_t i = 0; i < patch_count; ++i) {
                if (!patches[i].samples_cached) { all_cached = 0; break; }
            }
        }
        if (all_cached) {
            int sink_rc = AIM_OK;
            for (size_t i = 0; i < patch_count; ++i) {
                if (patches[i].sample_len > 0) {
                    sink_rc = sample_sink(basin_idx, result->atom_index, 0,
                                          (aim_int)patches[i].sample_len,
                                          patches[i].sample_xyz, patches[i].sample_wts, sample_user);
                    if (sink_rc != AIM_OK) break;
                }
            }
            if (sink_rc != AIM_OK) {
                for (size_t i = 0; i < patch_count; ++i) {
                    free(patches[i].sample_xyz);
                    free(patches[i].sample_wts);
                }
                free(work_indices);
                free(rank);
                free(patches);
                return sink_rc;
            }
        } else {
            double leaf_counts[4] = {0.0, 0.0, 1.0, 0.0};
            for (size_t i = 0; i < patch_count; ++i) work_indices[i] = i;
            int sink_rc = aim_flow_evaluate_patches(ctx, wfn, source, center, origin, beta, 0.0, chart,
                                                      cutoff, step_tolerance, radial_tolerance, max_radial_panels,
                                                      mirror_axes, basin_idx, result->atom_index, sample_sink, sample_user,
                                                      patches, patch_count, work_indices, leaf_counts);
            if (sink_rc != AIM_OK) {
                for (size_t i = 0; i < patch_count; ++i) {
                    free(patches[i].sample_xyz);
                    free(patches[i].sample_wts);
                }
                free(work_indices);
                free(rank);
                free(patches);
                return sink_rc;
            }
        }
    }
    memset(result->estimated_error, 0, sizeof(result->estimated_error));
    memset(result->estimated_angular_error, 0, sizeof(result->estimated_angular_error));
    memset(result->estimated_radial_error, 0, sizeof(result->estimated_radial_error));
    memcpy(result->estimated_error, error, sizeof(error));
    memcpy(result->estimated_angular_error, angular_error, sizeof(angular_error));
    memcpy(result->estimated_radial_error, radial_error, sizeof(radial_error));
    result->N = value[0];
    for (int32_t i = 0; i < 3; ++i) result->dipole[i] = value[1 + i];
    result->G = value[4];
    result->K = value[5];
    result->L = result->K - result->G;
    result->q = result->nuclear_charge - result->N;
    result->minimum_launch_outward = counts[2];
    result->maximum_flow_parameter = counts[3];
    result->n_streams = (int64_t)counts[0];
    result->n_flow_steps = (int64_t)counts[1];
    result->n_failed_streams = failed;
    result->n_angular_patches = (int32_t)patch_count;
    double max_scaled_error = 0.0;
    for (int32_t m = 0; m < n_props; ++m) {
        const double scale = m == 0 ? 1.0 : fmax(1.0, fabs(value[m]));
        max_scaled_error = fmax(max_scaled_error, error[m] / scale);
    }
    result->converged = status == AIM_OK && failed == 0 && max_scaled_error <= population_tolerance;
    result->status = result->converged ? AIM_OK
                                      : (status != AIM_OK && status != AIM_ERR_CONVERGE
                                             ? status : AIM_ERR_CONVERGE);
    for (size_t i = 0; i < patch_count; ++i) {
        free(patches[i].sample_xyz);
        free(patches[i].sample_wts);
    }
    free(work_indices);
    free(rank);
    free(patches);
    return result->status;
}

static int32_t aim_flow_nucleus_for_attractor(const aim_wfn *wfn, const double xyz[3])
{
    double best2 = 0.3 * 0.3;
    int32_t best = -1;
    for (int32_t atom = 0; atom < wfn->n_atoms; ++atom) {
        if (wfn->atomic_Z[atom] <= 0.0) continue;
        const double dx = xyz[0] - wfn->atom_xyz[3 * (size_t)atom];
        const double dy = xyz[1] - wfn->atom_xyz[3 * (size_t)atom + 1];
        const double dz = xyz[2] - wfn->atom_xyz[3 * (size_t)atom + 2];
        const double d2 = dx * dx + dy * dy + dz * dz;
        if (d2 < best2) { best2 = d2; best = atom; }
    }
    return best;
}

static double aim_flow_distance(const double a[3], const double b[3])
{
    return hypot(hypot(a[0] - b[0], a[1] - b[1]), a[2] - b[2]);
}

static void aim_flow_launch_plan(const aim_cp *cps, int32_t n_cp, int32_t target,
                                   double beta[1], double direction[3])
{
    const aim_cp *attractor = &cps[target];
    double nearest_stationary = DBL_MAX, nearest_other = DBL_MAX;
    const aim_cp *chart = NULL;
    for (int32_t i = 0; i < n_cp; ++i) {
        if (cps[i].type == AIM_CP_ATTRACTOR) {
            if (i == target) continue;
            const double d = aim_flow_distance(attractor->xyz, cps[i].xyz);
            if (d < nearest_other) nearest_other = d;
        } else {
            const double d = aim_flow_distance(attractor->xyz, cps[i].xyz);
            if (d < nearest_stationary) { nearest_stationary = d; chart = &cps[i]; }
        }
    }
    double radial_limit = DBL_MAX;
    if (nearest_stationary < DBL_MAX) radial_limit = nearest_stationary;
    if (nearest_other < DBL_MAX) radial_limit = fmin(radial_limit, 0.95 * nearest_other);
    if (radial_limit == DBL_MAX) radial_limit = 1.0;
    beta[0] = 0.86 * radial_limit;
    if (chart) {
        for (int32_t k = 0; k < 3; ++k) direction[k] = chart->xyz[k] - attractor->xyz[k];
    } else {
        double best = DBL_MAX;
        int32_t other = -1;
        for (int32_t i = 0; i < n_cp; ++i) {
            if (cps[i].type != AIM_CP_ATTRACTOR || i == target) continue;
            const double d = aim_flow_distance(attractor->xyz, cps[i].xyz);
            if (d < best) { best = d; other = i; }
        }
        if (other >= 0) {
            for (int32_t k = 0; k < 3; ++k) direction[k] = cps[other].xyz[k] - attractor->xyz[k];
        } else {
            direction[0] = 0.0; direction[1] = 0.0; direction[2] = 1.0;
        }
    }
}

static int32_t aim_flow_plane_axis(const aim_wfn *wfn, int32_t plane)
{
    if (!wfn || plane < 0 || plane >= wfn->n_bk_mirror_planes) return -1;
    int32_t axis = -1;
    for (int32_t k = 0; k < 3; ++k) {
        const double value = wfn->bk_mirror_normals[plane][k];
        if (value == 1.0) {
            if (axis >= 0) return -1;
            axis = k;
        } else if (value != 0.0) {
            return -1;
        }
    }
    return axis;
}

static int aim_flow_inactive_zero_ghost(const aim_wfn *wfn, int32_t atom)
{
    if (!wfn || atom < 0 || atom >= wfn->n_atoms || wfn->atomic_Z[atom] != 0.0) return 0;
    if (!wfn->ao_term_off || !wfn->terms || (wfn->n_edf > 0 && !wfn->edf_terms)) return 0;
    const double *xyz = &wfn->atom_xyz[3 * (size_t)atom];
    const int32_t n_terms = wfn->ao_term_off[wfn->nao];
    for (int32_t t = 0; t < n_terms; ++t) {
        const aim_prim_term *term = &wfn->terms[t];
        if (term->center[0] == xyz[0] && term->center[1] == xyz[1] && term->center[2] == xyz[2]) return 0;
    }
    for (int32_t t = 0; t < wfn->n_edf; ++t) {
        const aim_edf_term *term = &wfn->edf_terms[t];
        if (term->center[0] == xyz[0] && term->center[1] == xyz[1] && term->center[2] == xyz[2]) return 0;
    }
    return 1;
}

static void aim_flow_signed_transform(const double point[3], const double center[3],
                                       const aim_bk_signed_permutation *operation, double image[3])
{
    for (int32_t source = 0; source < 3; ++source) {
        const int32_t target = operation->target_axis[source];
        image[target] = center[target] + (double)operation->sign[source] * (point[source] - center[source]);
    }
}

static int32_t aim_flow_signed_atom(const aim_wfn *wfn, int32_t atom,
                                     const aim_bk_signed_permutation *operation)
{
    if (!wfn || atom < 0 || atom >= wfn->n_atoms || !operation ||
        aim_flow_inactive_zero_ghost(wfn, atom)) return -1;
    int32_t match = -1;
    for (int32_t b = 0; b < wfn->n_atoms; ++b) {
        if (aim_flow_inactive_zero_ghost(wfn, b)) continue;
        if (wfn->atomic_Z[b] != wfn->atomic_Z[atom]) continue;
        int exact_match = 1;
        for (int32_t source = 0; source < 3; ++source) {
            const int32_t target = operation->target_axis[source];
            if (!aim_exact_centered_coordinate_match(
                    wfn->atom_xyz[3 * (size_t)atom + (size_t)source],
                    wfn->bk_signed_permutation_center[source], operation->sign[source],
                    wfn->bk_signed_permutation_center[target], wfn->atom_xyz[3 * (size_t)b + (size_t)target])) {
                exact_match = 0;
                break;
            }
        }
        if (!exact_match) continue;
        if (match >= 0) return -1;
        match = b;
    }
    return match;
}

/* A state-level certificate is not enough to copy basin outputs: searched maxima must also form complete, unique
 * signed-permutation orbits. Critical-point coordinates are numerical, so match within one twentieth of the search
 * merge distance, with nuclear/non-nuclear identity and exact transformed atom identity as additional constraints. */
static int32_t aim_flow_signed_permutation_orbits(const aim_wfn *wfn, const aim_cp *cps, const int32_t *order,
                                                     const int32_t *nucleus, int32_t n_attractors, int use_symmetry,
                                                     int32_t *representative, int32_t *operation_index,
                                                     uint8_t *fixed_planes, int32_t plane_axes[3],
                                                     int32_t *n_unique_out, int *enabled_out)
{
    if (!wfn || !cps || !order || !nucleus || n_attractors < 1 || !representative || !operation_index ||
        !fixed_planes || !plane_axes || !n_unique_out || !enabled_out) return AIM_ERR_ARG;
    for (int32_t a = 0; a < n_attractors; ++a) {
        representative[a] = a;
        operation_index[a] = 0;
        fixed_planes[a] = 0;
    }
    for (int32_t p = 0; p < 3; ++p) plane_axes[p] = -1;
    *n_unique_out = n_attractors;
    *enabled_out = 0;
    if (!use_symmetry || fegetround() != FE_TONEAREST) return AIM_OK;
    const int32_t n_operations = use_symmetry ? wfn->n_bk_signed_permutations : 0;
    const int32_t n_planes = use_symmetry ? wfn->n_bk_mirror_planes : 0;
    if (n_operations < 2 || n_operations > AIM_BK_MAX_SIGNED_PERMUTATIONS || n_planes < 0 || n_planes > 3 ||
        (size_t)n_operations > SIZE_MAX / (size_t)n_attractors / sizeof(int32_t)) {
        return AIM_OK;
    }
    const size_t map_size = (size_t)n_operations * (size_t)n_attractors;
    int32_t *image = (int32_t *)malloc(map_size * sizeof(*image));
    uint8_t *seen = (uint8_t *)calloc((size_t)n_attractors, sizeof(*seen));
    int32_t plane_operation[3] = {-1, -1, -1};
    if (!image || !seen) { free(image); free(seen); return AIM_ERR_NOMEM; }
    int valid = 1;
    for (int32_t p = 0; p < n_planes && valid; ++p) {
        plane_axes[p] = aim_flow_plane_axis(wfn, p);
        if (plane_axes[p] < 0) { valid = 0; break; }
        const int32_t axis = plane_axes[p];
        for (int32_t op = 0; op < n_operations; ++op) {
            const aim_bk_signed_permutation *candidate = &wfn->bk_signed_permutations[op];
            if (candidate->target_axis[0] == 0 && candidate->target_axis[1] == 1 && candidate->target_axis[2] == 2 &&
                candidate->sign[axis] == -1 && candidate->sign[(axis + 1) % 3] == 1 &&
                candidate->sign[(axis + 2) % 3] == 1) {
                plane_operation[p] = op;
                break;
            }
        }
        if (plane_operation[p] < 0) { valid = 0; break; }
    }
    for (int32_t op = 0; op < n_operations && valid; ++op) {
        const aim_bk_signed_permutation *operation = &wfn->bk_signed_permutations[op];
        for (int32_t a = 0; a < n_attractors && valid; ++a) {
            const aim_cp *source = &cps[order[a]];
            double target_xyz[3];
            aim_flow_signed_transform(source->xyz, wfn->bk_signed_permutation_center, operation, target_xyz);
            int32_t target_atom = -1;
            if (nucleus[a] >= 0) {
                target_atom = aim_flow_signed_atom(wfn, nucleus[a], operation);
                if (target_atom < 0) { valid = 0; break; }
            }
            int32_t match = -1;
            for (int32_t b = 0; b < n_attractors; ++b) {
                if ((nucleus[b] < 0) != (nucleus[a] < 0)) continue;
                if (nucleus[a] >= 0 && nucleus[b] != target_atom) continue;
                if (aim_flow_distance(cps[order[b]].xyz, target_xyz) > 5e-7) continue;
                if (nucleus[a] < 0) {
                    int exact_origin_map = 1;
                    for (int32_t source_axis = 0; source_axis < 3; ++source_axis) {
                        const int32_t target_axis = operation->target_axis[source_axis];
                        if (!aim_exact_centered_coordinate_match(
                                source->xyz[source_axis], wfn->bk_signed_permutation_center[source_axis],
                                operation->sign[source_axis], wfn->bk_signed_permutation_center[target_axis],
                                cps[order[b]].xyz[target_axis])) {
                            exact_origin_map = 0;
                            break;
                        }
                    }
                    if (!exact_origin_map) continue;
                }
                if (match >= 0) { valid = 0; break; }
                match = b;
            }
            if (match < 0) valid = 0;
            image[(size_t)op * (size_t)n_attractors + (size_t)a] = match;
        }
        if (!valid) break;
        memset(seen, 0, (size_t)n_attractors * sizeof(*seen));
        for (int32_t a = 0; a < n_attractors; ++a) {
            const int32_t b = image[(size_t)op * (size_t)n_attractors + (size_t)a];
            if (b < 0 || b >= n_attractors || seen[b]) { valid = 0; break; }
            seen[b] = 1;
        }
        if (op == 0) {
            for (int32_t a = 0; a < n_attractors; ++a) {
                if (image[(size_t)a] != a) { valid = 0; break; }
            }
        }
    }
    if (valid) {
        int32_t n_unique = 0;
        for (int32_t a = 0; a < n_attractors; ++a) {
            for (int32_t p = 0; p < n_planes; ++p) {
                const int32_t axis = plane_axes[p];
                const double *cp_xyz = cps[order[a]].xyz;
                const double *origin_xyz = nucleus[a] >= 0
                                               ? &wfn->atom_xyz[3 * (size_t)nucleus[a]]
                                               : cps[order[a]].xyz;
                if (image[(size_t)plane_operation[p] * (size_t)n_attractors + (size_t)a] == a &&
                    cp_xyz[axis] == wfn->bk_mirror_cbar[axis] &&
                    origin_xyz[axis] == wfn->bk_mirror_cbar[axis]) {
                    fixed_planes[a] |= (uint8_t)(1u << p);
                }
            }
            int32_t best = n_attractors;
            for (int32_t op = 0; op < n_operations; ++op) {
                const int32_t b = image[(size_t)op * (size_t)n_attractors + (size_t)a];
                if (b < best) best = b;
            }
            if (best >= n_attractors) { valid = 0; break; }
            representative[a] = best;
            operation_index[a] = -1;
            for (int32_t op = 0; op < n_operations; ++op) {
                if (image[(size_t)op * (size_t)n_attractors + (size_t)best] == a) {
                    operation_index[a] = op;
                    break;
                }
            }
            if (operation_index[a] < 0) { valid = 0; break; }
            if (best == a) ++n_unique;
        }
        for (int32_t a = 0; a < n_attractors && valid; ++a) {
            const int32_t rep = representative[a];
            if (rep < 0 || rep >= n_attractors || representative[rep] != rep ||
                image[(size_t)operation_index[a] * (size_t)n_attractors + (size_t)rep] != a) {
                valid = 0;
                break;
            }
            for (int32_t op = 0; op < n_operations; ++op) {
                const int32_t image_atom = image[(size_t)op * (size_t)n_attractors + (size_t)a];
                if (image_atom < 0 || image_atom >= n_attractors || representative[image_atom] != rep) {
                    valid = 0;
                    break;
                }
            }
        }
        if (valid) {
            *n_unique_out = n_unique;
            *enabled_out = 1;
        }
    }
    free(image);
    free(seen);
    if (!valid) {
        for (int32_t p = 0; p < 3; ++p) plane_axes[p] = -1;
        for (int32_t a = 0; a < n_attractors; ++a) {
            representative[a] = a;
            operation_index[a] = 0;
            fixed_planes[a] = 0;
        }
    }
    return AIM_OK;
}

static uint8_t aim_flow_fixed_sector_axes(uint8_t fixed_planes, int32_t n_planes, const int32_t plane_axes[3])
{
    uint8_t axes = 0;
    int32_t count = 0;
    for (int32_t p = 0; p < n_planes && p < 3 && count < 2; ++p) {
        if (!(fixed_planes & (uint8_t)(1u << p)) || plane_axes[p] < 0) continue;
        axes |= (uint8_t)(1u << plane_axes[p]);
        ++count;
    }
    return axes;
}

static void aim_flow_project_result(const aim_wfn *wfn, const aim_cp *cps, const int32_t *order,
                                      const int32_t *nucleus, const aim_bk_signed_permutation *operation,
                                      int32_t target, const aim_basin_flow_result *source,
                                      aim_basin_flow_result *destination)
{
    *destination = *source;
    destination->attractor_index = target;
    destination->atom_index = nucleus[target];
    destination->n_failed_streams = 0;
    destination->n_streams = 0;
    destination->n_flow_steps = 0;
    destination->n_angular_patches = 0;
    destination->nuclear_charge = nucleus[target] >= 0 ? wfn->atomic_Z[nucleus[target]] : 0.0;
    memcpy(destination->attractor_xyz, cps[order[target]].xyz, sizeof(destination->attractor_xyz));
    if (nucleus[target] >= 0) {
        memcpy(destination->moment_origin_xyz, &wfn->atom_xyz[3 * (size_t)nucleus[target]],
               sizeof(destination->moment_origin_xyz));
    } else {
        memcpy(destination->moment_origin_xyz, cps[order[target]].xyz, sizeof(destination->moment_origin_xyz));
    }
    for (int32_t source_axis = 0; source_axis < 3; ++source_axis) {
        const int32_t target_axis = operation->target_axis[source_axis];
        const double sign = (double)operation->sign[source_axis];
        destination->dipole[target_axis] = sign * source->dipole[source_axis];
        destination->estimated_error[1 + target_axis] = source->estimated_error[1 + source_axis];
        destination->estimated_angular_error[1 + target_axis] =
            source->estimated_angular_error[1 + source_axis];
        destination->estimated_radial_error[1 + target_axis] =
            source->estimated_radial_error[1 + source_axis];
    }
    destination->q = destination->nuclear_charge - destination->N;
}

static int aim_flow_check_launch_sphere(const aim_wfn *wfn, const aim_density_source *source,
                                          const double center[3],
                                          double *beta, double cutoff, double *minimum_outward)
{
    enum { N_SAMPLE = 512, MAX_SHRINK = 64 };
    if ((!wfn && !source) || !center || !beta || !minimum_outward || !(*beta > 0.0)) return 0;
    const size_t scratch_elems = source
        ? (source->n_scratch > 0 ? (size_t)source->n_scratch : 1u)
        : ((size_t)wfn->nao > 0 && (size_t)wfn->nao <= SIZE_MAX / (10u * sizeof(double))
               ? 10u * (size_t)wfn->nao : 0u);
    if (scratch_elems == 0 || scratch_elems > SIZE_MAX / sizeof(double)) return 0;
    double *scratch = (double *)malloc(scratch_elems * sizeof(double));
    if (!scratch) return 0;
    aim_flow_state state = {wfn, source, NULL, NULL, NULL, center, scratch, 0};
    const double golden_angle = AIM_PI * (3.0 - sqrt(5.0));
    const int spherical = source ? 0 : aim_flow_has_spherical_density(wfn, center);
    const int32_t n_sample = spherical ? 1 : N_SAMPLE;
    int passed = 0;
    for (int32_t shrink = 0; shrink < MAX_SHRINK && !passed; ++shrink) {
        passed = 1;
        double min_out = DBL_MAX;
        for (int32_t i = 0; i < n_sample; ++i) {
            double normal[3];
            if (spherical) {
                normal[0] = 0.0; normal[1] = 0.0; normal[2] = 1.0;
            } else {
                const double z = 1.0 - 2.0 * ((double)i + 0.5) / (double)N_SAMPLE;
                const double r = sqrt(fmax(0.0, 1.0 - z * z));
                const double phi = golden_angle * (double)i;
                normal[0] = r * cos(phi); normal[1] = r * sin(phi); normal[2] = z;
            }
            double xyz[3], rho = 0.0, grad[3], hess[9], lap = 0.0, G = 0.0, K = 0.0;
            for (int32_t k = 0; k < 3; ++k) xyz[k] = center[k] + *beta * normal[k];
            aim_flow_fields(&state, xyz, &rho, grad, hess, &lap, &G, &K);
            const double norm = hypot(hypot(grad[0], grad[1]), grad[2]);
            const double scale = norm + 1e-5 * rho;
            const double outward = scale > 0.0 ? -(grad[0] * normal[0] + grad[1] * normal[1] + grad[2] * normal[2]) / scale : -1.0;
            min_out = fmin(min_out, outward);
            if (!(rho > cutoff) || !(outward > 0.0) || !isfinite(rho) || !isfinite(outward)) passed = 0;
        }
        *minimum_outward = min_out;
        if (!passed) *beta *= 0.8;
        if (*beta < 1e-7) break;
    }
    free(scratch);
    return passed;
}

static int32_t aim_flow_center_for_attractor(const aim_density_source *source, const double xyz[3])
{
    if (!source || !source->center_xyz || source->n_centers < 1) return -1;
    int32_t best = -1;
    double best_r2 = 0.0;
    for (int32_t i = 0; i < source->n_centers; ++i) {
        const double *c = source->center_xyz + 3 * i;
        const double dx = xyz[0] - c[0];
        const double dy = xyz[1] - c[1];
        const double dz = xyz[2] - c[2];
        const double r2 = dx * dx + dy * dy + dz * dz;
        double cap_r = 0.30;
        if (source->n_centers >= 2) {
            double nn2 = DBL_MAX;
            for (int32_t j = 0; j < source->n_centers; ++j) {
                if (j == i) continue;
                const double *cj = source->center_xyz + 3 * j;
                const double ox = c[0] - cj[0], oy = c[1] - cj[1], oz = c[2] - cj[2];
                const double d2 = ox * ox + oy * oy + oz * oz;
                if (d2 < nn2) nn2 = d2;
            }
            if (nn2 < DBL_MAX) {
                double max_frac = 0.45 * sqrt(nn2);
                if (max_frac < cap_r) cap_r = max_frac;
            }
        }
        if (r2 <= cap_r * cap_r && (best < 0 || r2 < best_r2)) {
            best = i;
            best_r2 = r2;
        }
    }
    return best;
}

typedef struct aim_flow_becke_job {
    const aim_wfn *wfn;
    const aim_density_source *source;
    aim_kinetic_eval_fn kinetic_eval;
    void *kinetic_user;
    aim_int kinetic_n_scratch;
    int32_t n_attractors;
    aim_basin_flow_result *basins;
    const double *trap_center_xyz;
    const double *trap_radius;
    const double *pts_xyz;
    const double *pts_w;
    size_t n_pts;
    double cutoff;
    int32_t emit_samples;
    aim_flow_sample_sink_fn sample_sink;
    void *sample_user;
    int32_t n_threads;
    double *thr_val;
    int64_t *thr_pts;
    int64_t *thr_steps;
    int64_t *thr_failed;
} aim_flow_becke_job;

static int32_t aim_flow_becke_eval_rg(
    const aim_wfn *wfn, const aim_density_source *source, const double xyz[3],
    double *scratch, double *rho_out, double grad_out[3])
{
    if (source) {
        double rho = NAN;
        int32_t rc = source->eval(source->user, xyz, 1, scratch, &rho, grad_out, NULL);
        if (rc != AIM_OK || !isfinite(rho)) return 0;
        *rho_out = rho;
        return 1;
    }
    double rho = NAN;
    aim_eval_density_point_buf(wfn, xyz, 1, scratch, &rho, grad_out, NULL, NULL, NULL, NULL);
    if (!isfinite(rho)) return 0;
    *rho_out = rho;
    return 1;
}

static void aim_flow_becke_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    aim_flow_becke_job *job = (aim_flow_becke_job *)arg;
    const int32_t nb = job->n_attractors;
    const int32_t utid = (tid >= 0 && tid < job->n_threads) ? tid : 0;
    const size_t scratch_elems = job->source
        ? (job->source->n_scratch > 0 ? (size_t)job->source->n_scratch : 1u)
        : ((size_t)job->wfn->nao > 0 && (size_t)job->wfn->nao <= SIZE_MAX / (10u * sizeof(double))
               ? 10u * (size_t)job->wfn->nao : 0u);
    if (scratch_elems == 0u || scratch_elems > SIZE_MAX / sizeof(double)) {
        job->thr_failed[utid] += (int64_t)(end - begin);
        return;
    }
    double *scratch = (double *)malloc(scratch_elems * sizeof(double));
    double *kinetic_scratch = NULL;
    if (job->kinetic_eval) {
        const size_t k_elems = job->kinetic_n_scratch > 0 ? (size_t)job->kinetic_n_scratch : 1u;
        kinetic_scratch = (double *)malloc(k_elems * sizeof(double));
    }
    enum { AIM_BECKE_BATCH = 64 };
    double *buf_xyz = job->emit_samples
        ? (double *)malloc((size_t)nb * AIM_BECKE_BATCH * 3u * sizeof(double)) : NULL;
    double *buf_wts = job->emit_samples
        ? (double *)malloc((size_t)nb * AIM_BECKE_BATCH * sizeof(double)) : NULL;
    int32_t *buf_cnt = job->emit_samples
        ? (int32_t *)calloc((size_t)nb, sizeof(int32_t)) : NULL;
    if (!scratch || (job->kinetic_eval && !kinetic_scratch) ||
        (job->emit_samples && (!buf_xyz || !buf_wts || !buf_cnt))) {
        free(scratch); free(kinetic_scratch); free(buf_xyz); free(buf_wts); free(buf_cnt);
        job->thr_failed[utid] += (int64_t)(end - begin);
        return;
    }
    aim_flow_state state = {
        job->wfn, job->source, job->kinetic_eval, job->kinetic_user, kinetic_scratch,
        NULL, scratch, 0
    };
    const int32_t need_kin = (!job->source || job->kinetic_eval) ? 1 : 0;
    double *val = &job->thr_val[(size_t)utid * (size_t)nb * (size_t)AIM_FLOW_PROPERTIES];
    int64_t *pts_cnt = &job->thr_pts[(size_t)utid * (size_t)nb];
    int64_t *steps_acc = &job->thr_steps[(size_t)utid * (size_t)nb];
    int64_t failed_local = 0;

    for (aim_int idx = begin; idx < end; ++idx) {
        const double *pt = &job->pts_xyz[3u * (size_t)idx];
        const double w = job->pts_w[idx];
        double rho = 0.0, g[3] = {0.0, 0.0, 0.0}, G = 0.0, K = 0.0;
        aim_flow_fields(&state, pt, &rho, (nb > 1) ? g : NULL, NULL, NULL,
                        need_kin ? &G : NULL, need_kin ? &K : NULL);
        if (!isfinite(rho)) {
            ++failed_local;
            continue;
        }
        if (rho <= 0.0 || fabs(w) * rho <= 1e-18) continue;

        int32_t basin = -1;
        int32_t steps = 0;
        if (nb == 1) {
            basin = 0;
        } else {
            double min_d2 = DBL_MAX;
            int32_t best_a = 0;
            for (int32_t a = 0; a < nb; ++a) {
                const double *att = job->basins[a].attractor_xyz;
                const double dx = pt[0] - att[0], dy = pt[1] - att[1], dz = pt[2] - att[2];
                const double d2 = dx * dx + dy * dy + dz * dz;
                int captured = (d2 <= job->basins[a].beta_radius * job->basins[a].beta_radius);
                if (!captured && job->trap_radius && job->trap_radius[a] > 0.0) {
                    const double *tc = &job->trap_center_xyz[3 * (size_t)a];
                    const double tx = pt[0] - tc[0], ty = pt[1] - tc[1], tz = pt[2] - tc[2];
                    if (tx * tx + ty * ty + tz * tz <= job->trap_radius[a] * job->trap_radius[a]) {
                        captured = 1;
                    }
                }
                if (captured) {
                    basin = a;
                    break;
                }
                if (d2 < min_d2) { min_d2 = d2; best_a = a; }
            }
            if (basin < 0 && rho <= job->cutoff) {
                basin = best_a;
            }
            if (basin < 0) {
                double x[3] = {pt[0], pt[1], pt[2]};
                double r_cur = rho;
                double g_cur[3] = {g[0], g[1], g[2]};
                double h_cur = 1.5;
                for (int32_t it = 0; it < 1024; ++it) {
                    min_d2 = DBL_MAX;
                    best_a = 0;
                    for (int32_t a = 0; a < nb; ++a) {
                        const double *att = job->basins[a].attractor_xyz;
                        const double dx = x[0] - att[0], dy = x[1] - att[1], dz = x[2] - att[2];
                        const double d2 = dx * dx + dy * dy + dz * dz;
                        int captured = (d2 <= job->basins[a].beta_radius * job->basins[a].beta_radius);
                        if (!captured && job->trap_radius && job->trap_radius[a] > 0.0) {
                            const double *tc = &job->trap_center_xyz[3 * (size_t)a];
                            const double tx = x[0] - tc[0], ty = x[1] - tc[1], tz = x[2] - tc[2];
                            if (tx * tx + ty * ty + tz * tz <= job->trap_radius[a] * job->trap_radius[a]) {
                                captured = 1;
                            }
                        }
                        if (captured) {
                            basin = a;
                            break;
                        }
                        if (d2 < min_d2) { min_d2 = d2; best_a = a; }
                    }
                    if (basin >= 0) break;
                    const double gn = hypot(hypot(g_cur[0], g_cur[1]), g_cur[2]);
                    if (!(gn > 1e-11) || !isfinite(gn)) {
                        basin = best_a;
                        break;
                    }
                    const double inv_gn = 1.0 / gn;
                    const double u[3] = {g_cur[0] * inv_gn, g_cur[1] * inv_gn, g_cur[2] * inv_gn};
                    const double h_cap = fmax(1e-5, fmin(1.5, 0.32 * sqrt(min_d2)));
                    double h = fmin(h_cur, h_cap);
                    double xm[3] = {x[0] + 0.5 * h * u[0], x[1] + 0.5 * h * u[1], x[2] + 0.5 * h * u[2]};
                    double rm = 0.0, gm[3] = {0.0, 0.0, 0.0};
                    double um[3] = {u[0], u[1], u[2]};
                    if (aim_flow_becke_eval_rg(job->wfn, job->source, xm, scratch, &rm, gm)) {
                        const double gnm = hypot(hypot(gm[0], gm[1]), gm[2]);
                        if (gnm > 1e-13 && isfinite(gnm)) {
                            const double inv_gnm = 1.0 / gnm;
                            um[0] = gm[0] * inv_gnm;
                            um[1] = gm[1] * inv_gnm;
                            um[2] = gm[2] * inv_gnm;
                        }
                    }
                    double xt[3] = {x[0] + h * um[0], x[1] + h * um[1], x[2] + h * um[2]};
                    double rt = 0.0, gt[3] = {0.0, 0.0, 0.0};
                    int ok_t = aim_flow_becke_eval_rg(job->wfn, job->source, xt, scratch, &rt, gt);
                    steps += 2;
                    if (!ok_t || rt < r_cur) {
                        for (int32_t hs = 0; hs < 12; ++hs) {
                            h *= 0.5;
                            xt[0] = x[0] + h * u[0];
                            xt[1] = x[1] + h * u[1];
                            xt[2] = x[2] + h * u[2];
                            ok_t = aim_flow_becke_eval_rg(job->wfn, job->source, xt, scratch, &rt, gt);
                            ++steps;
                            if (ok_t && rt >= r_cur) break;
                        }
                        h_cur = fmax(1e-6, h);
                    } else {
                        h_cur = fmin(1.5, 1.5 * h);
                    }
                    if (!ok_t) {
                        basin = -1;
                        break;
                    }
                    x[0] = xt[0]; x[1] = xt[1]; x[2] = xt[2];
                    r_cur = rt;
                    g_cur[0] = gt[0]; g_cur[1] = gt[1]; g_cur[2] = gt[2];
                }
                if (basin < 0) {
                    const double b_lim = 2.0 * job->basins[best_a].beta_radius;
                    if (min_d2 <= b_lim * b_lim) basin = best_a;
                }
            }
        }
        if (basin < 0 || basin >= nb) {
            ++failed_local;
            continue;
        }

        double *bv = &val[(size_t)basin * (size_t)AIM_FLOW_PROPERTIES];
        const double *orig = job->basins[basin].moment_origin_xyz;
        bv[0] += w * rho;
        bv[1] += -w * (pt[0] - orig[0]) * rho;
        bv[2] += -w * (pt[1] - orig[1]) * rho;
        bv[3] += -w * (pt[2] - orig[2]) * rho;
        if (need_kin) {
            bv[4] += w * G;
            bv[5] += w * K;
        }
        ++pts_cnt[basin];
        steps_acc[basin] += (int64_t)steps;

        if (job->emit_samples) {
            int32_t c = buf_cnt[basin];
            double *px = &buf_xyz[((size_t)basin * AIM_BECKE_BATCH + (size_t)c) * 3u];
            px[0] = pt[0]; px[1] = pt[1]; px[2] = pt[2];
            buf_wts[(size_t)basin * AIM_BECKE_BATCH + (size_t)c] = w;
            buf_cnt[basin] = ++c;
            if (c == AIM_BECKE_BATCH) {
                (void)job->sample_sink(
                    basin, job->basins[basin].atom_index, utid, (aim_int)c,
                    &buf_xyz[(size_t)basin * AIM_BECKE_BATCH * 3u],
                    &buf_wts[(size_t)basin * AIM_BECKE_BATCH], job->sample_user);
                buf_cnt[basin] = 0;
            }
        }
    }

    if (job->emit_samples) {
        for (int32_t b = 0; b < nb; ++b) {
            if (buf_cnt[b] > 0) {
                (void)job->sample_sink(
                    b, job->basins[b].atom_index, utid, (aim_int)buf_cnt[b],
                    &buf_xyz[(size_t)b * AIM_BECKE_BATCH * 3u],
                    &buf_wts[(size_t)b * AIM_BECKE_BATCH], job->sample_user);
            }
        }
    }
    job->thr_failed[utid] += failed_local;
    free(buf_xyz); free(buf_wts); free(buf_cnt);
    free(kinetic_scratch); free(scratch);
}

static int32_t aim_flow_build_becke_grid(
    int32_t n_mc, const double *mc_xyz, const double *rab,
    int32_t nrad, int32_t ntheta, int32_t nphi,
    double **pts_xyz_out, double **pts_w_out, size_t *n_pts_out)
{
    const size_t cap = (size_t)n_mc * (size_t)nrad * (size_t)ntheta * (size_t)nphi;
    double *xr = (double *)malloc((size_t)nrad * sizeof(double));
    double *wr = (double *)malloc((size_t)nrad * sizeof(double));
    double *xt = (double *)malloc((size_t)ntheta * sizeof(double));
    double *wt = (double *)malloc((size_t)ntheta * sizeof(double));
    double *dist = (double *)malloc((size_t)n_mc * sizeof(double));
    double *pw = (double *)malloc((size_t)n_mc * sizeof(double));
    double *pts_xyz = (double *)malloc(cap * 3u * sizeof(double));
    double *pts_w = (double *)malloc(cap * sizeof(double));
    if (!xr || !wr || !xt || !wt || !dist || !pw || !pts_xyz || !pts_w) {
        free(xr); free(wr); free(xt); free(wt); free(dist); free(pw); free(pts_xyz); free(pts_w);
        return AIM_ERR_NOMEM;
    }
    aim_gauss_legendre(nrad, xr, wr);
    aim_gauss_legendre(ntheta, xt, wt);
    const double R_mk = 4.5;
    size_t pos = 0u;
    for (int32_t a = 0; a < n_mc; ++a) {
        const double *Ac = &mc_xyz[3 * a];
        for (int32_t ir = 0; ir < nrad; ++ir) {
            const double xm = 0.5 * (1.0 + xr[ir]);
            const double wx = 0.5 * wr[ir];
            const double x3 = xm * xm * xm;
            if (x3 >= 1.0 - 1e-15) continue;
            const double r = -R_mk * log(1.0 - x3);
            const double wr_s = wx * (3.0 * R_mk * xm * xm / (1.0 - x3)) * r * r;
            for (int32_t it = 0; it < ntheta; ++it) {
                const double ct = xt[it];
                const double st = sqrt(fmax(0.0, 1.0 - ct * ct));
                const double wa = wt[it] * (AIM_TWO_PI / (double)nphi);
                for (int32_t ip = 0; ip < nphi; ++ip) {
                    const double phi = AIM_TWO_PI * ((double)ip + 0.5) / (double)nphi;
                    const double pt[3] = {
                        Ac[0] + r * st * cos(phi),
                        Ac[1] + r * st * sin(phi),
                        Ac[2] + r * ct
                    };
                    double wb = 1.0;
                    if (n_mc > 1) {
                        for (int32_t b = 0; b < n_mc; ++b) {
                            const double dx = pt[0] - mc_xyz[3 * b + 0];
                            const double dy = pt[1] - mc_xyz[3 * b + 1];
                            const double dz = pt[2] - mc_xyz[3 * b + 2];
                            dist[b] = sqrt(dx * dx + dy * dy + dz * dz);
                            pw[b] = 1.0;
                        }
                        for (int32_t i = 0; i < n_mc; ++i) {
                            for (int32_t j = i + 1; j < n_mc; ++j) {
                                const double rij = rab[(size_t)i * (size_t)n_mc + (size_t)j];
                                if (!(rij > 1e-14)) continue;
                                double nu = (dist[i] - dist[j]) / rij;
                                for (int iter = 0; iter < 3; ++iter) {
                                    nu = 1.5 * nu - 0.5 * nu * nu * nu;
                                }
                                const double s = 0.5 * (1.0 - nu);
                                pw[i] *= s;
                                pw[j] *= 1.0 - s;
                            }
                        }
                        double sum_pw = 0.0;
                        for (int32_t b = 0; b < n_mc; ++b) sum_pw += pw[b];
                        wb = (sum_pw > 0.0) ? (pw[a] / sum_pw) : 0.0;
                    }
                    if (wb > 1e-16) {
                        pts_xyz[3u * pos + 0u] = pt[0];
                        pts_xyz[3u * pos + 1u] = pt[1];
                        pts_xyz[3u * pos + 2u] = pt[2];
                        pts_w[pos++] = wr_s * wa * wb;
                    }
                }
            }
        }
    }
    free(xr); free(wr); free(xt); free(wt); free(dist); free(pw);
    *pts_xyz_out = pts_xyz;
    *pts_w_out = pts_w;
    *n_pts_out = pos;
    return AIM_OK;
}

static int32_t aim_flow_integrate_superbasins_becke(
    aim_ctx *ctx, const aim_wfn *wfn, const aim_density_source *source,
    const aim_basin_flow_options *options, int32_t n_attractors,
    aim_basin_flow_result *basins_out,
    const aim_cp *cps, int32_t n_cps,
    aim_flow_sample_sink_fn sample_sink, void *sample_user)
{
    const int32_t n_centers = source ? source->n_centers : wfn->n_atoms;
    double *mc_xyz = (double *)malloc(3u * (size_t)(n_centers + n_attractors) * sizeof(double));
    double *trap_center_xyz = (double *)calloc(3u * (size_t)n_attractors, sizeof(double));
    double *trap_radius = (double *)calloc((size_t)n_attractors, sizeof(double));
    if (!mc_xyz || !trap_center_xyz || !trap_radius) {
        free(mc_xyz); free(trap_center_xyz); free(trap_radius);
        return AIM_ERR_NOMEM;
    }
    int32_t n_mc = 0;
    for (int pass_mc = 0; pass_mc < 2 && n_mc == 0; ++pass_mc) {
        for (int32_t c = 0; c < n_centers; ++c) {
            if (!source && wfn->atomic_Z && !(wfn->atomic_Z[c] > 0.0)) continue;
            const double *cxyz = source ? &source->center_xyz[3 * c] : &wfn->atom_xyz[3 * c];
            if (pass_mc == 0 && !source && wfn && wfn->ao_term_off && wfn->terms && wfn->nao > 0) {
                int has_basis = 0;
                const int32_t n_terms = wfn->ao_term_off[wfn->nao];
                for (int32_t t = 0; t < n_terms; ++t) {
                    if (aim_flow_distance(wfn->terms[t].center, cxyz) <= 1e-3) {
                        has_basis = 1;
                        break;
                    }
                }
                if (!has_basis && wfn->edf_terms && wfn->n_edf > 0) {
                    for (int32_t e = 0; e < wfn->n_edf; ++e) {
                        if (aim_flow_distance(wfn->edf_terms[e].center, cxyz) <= 1e-3) {
                            has_basis = 1;
                            break;
                        }
                    }
                }
                if (!has_basis) continue;
            }
            memcpy(&mc_xyz[3 * n_mc], cxyz, 3u * sizeof(double));
            ++n_mc;
        }
    }
    for (int32_t a = 0; a < n_attractors; ++a) {
        if (basins_out[a].atom_index >= 0) continue;
        const double *axyz = basins_out[a].attractor_xyz;
        int dup = 0;
        for (int32_t c = 0; c < n_mc; ++c) {
            if (aim_flow_distance(axyz, &mc_xyz[3 * c]) <= 0.25) { dup = 1; break; }
        }
        if (!dup) {
            memcpy(&mc_xyz[3 * n_mc], axyz, 3u * sizeof(double));
            ++n_mc;
        }
    }
    if (n_mc < 1) { free(mc_xyz); free(trap_center_xyz); free(trap_radius); return AIM_ERR_ARG; }

    int has_micro = 0;
    for (int32_t a = 0; a < n_attractors; ++a) {
        if (basins_out[a].beta_radius < 0.05) {
            has_micro = 1;
            if (basins_out[a].atom_index >= 0 && cps && n_cps > 0) {
                const double *orig = basins_out[a].moment_origin_xyz;
                const double d_att = aim_flow_distance(basins_out[a].attractor_xyz, orig);
                double max_inner = d_att;
                double min_forbidden = 1e30;
                for (int32_t k = 0; k < n_cps; ++k) {
                    const double dk = aim_flow_distance(cps[k].xyz, orig);
                    if (cps[k].type == AIM_CP_ATTRACTOR) {
                        if (aim_flow_distance(cps[k].xyz, basins_out[a].attractor_xyz) > 1e-4) {
                            min_forbidden = fmin(min_forbidden, dk);
                        }
                    } else if (cps[k].type == AIM_CP_BOND) {
                        min_forbidden = fmin(min_forbidden, dk);
                    } else {
                        if (dk < 0.05) {
                            max_inner = fmax(max_inner, dk);
                        } else {
                            min_forbidden = fmin(min_forbidden, dk);
                        }
                    }
                }
                for (int32_t b = 0; b < n_attractors; ++b) {
                    if (b == a) continue;
                    min_forbidden = fmin(min_forbidden, aim_flow_distance(basins_out[b].attractor_xyz, orig));
                }
                for (int32_t c = 0; c < n_mc; ++c) {
                    const double dc = aim_flow_distance(&mc_xyz[3 * c], orig);
                    if (dc > 1e-4) min_forbidden = fmin(min_forbidden, dc);
                }
                if (d_att < 0.05 && max_inner < 0.05 && min_forbidden > 3.0 * fmax(max_inner, 1e-3)) {
                    double r_try = fmin(0.25, 0.45 * min_forbidden);
                    double min_out = 0.0;
                    if (aim_flow_check_launch_sphere(wfn, source, orig, &r_try, options->density_cutoff, &min_out) &&
                        r_try > 1.35 * max_inner) {
                        memcpy(&trap_center_xyz[3 * a], orig, 3u * sizeof(double));
                        trap_radius[a] = r_try;
                    }
                }
            }
        }
    }

    double *rab = (double *)calloc((size_t)n_mc * (size_t)n_mc, sizeof(double));
    if (!rab) { free(mc_xyz); free(trap_center_xyz); free(trap_radius); return AIM_ERR_NOMEM; }
    for (int32_t i = 0; i < n_mc; ++i) {
        for (int32_t j = 0; j < n_mc; ++j) {
            if (i != j) rab[(size_t)i * (size_t)n_mc + (size_t)j] = aim_flow_distance(&mc_xyz[3 * i], &mc_xyz[3 * j]);
        }
    }

    int32_t n_threads = ctx ? aim_ctx_num_threads(ctx) : 1;
    if (n_threads < 1) n_threads = 1;
    double *val_lvl[2] = {NULL, NULL};
    int64_t *pts_lvl[2] = {NULL, NULL};
    int64_t *steps_lvl[2] = {NULL, NULL};
    int64_t failed_lvl[2] = {0, 0};
    for (int lvl = 0; lvl < 2; ++lvl) {
        val_lvl[lvl] = (double *)calloc((size_t)n_attractors * (size_t)AIM_FLOW_PROPERTIES, sizeof(double));
        pts_lvl[lvl] = (int64_t *)calloc((size_t)n_attractors, sizeof(int64_t));
        steps_lvl[lvl] = (int64_t *)calloc((size_t)n_attractors, sizeof(int64_t));
        if (!val_lvl[lvl] || !pts_lvl[lvl] || !steps_lvl[lvl]) {
            for (int k = 0; k <= lvl; ++k) { free(val_lvl[k]); free(pts_lvl[k]); free(steps_lvl[k]); }
            free(rab); free(mc_xyz); free(trap_center_xyz); free(trap_radius);
            return AIM_ERR_NOMEM;
        }
    }

    const int32_t grid_rad[2] = {
        72,
        (has_micro || options->population_tolerance < 1e-3) ? 128 : 96
    };
    const int32_t grid_th[2]  = {12, (options->population_tolerance >= 1e-3) ? 16 : 24};
    const int32_t grid_ph[2]  = {24, (options->population_tolerance >= 1e-3) ? 32 : 48};

    int32_t build_rc = AIM_OK;
    for (int lvl = 0; lvl < 2; ++lvl) {
        double *pts_xyz = NULL, *pts_w = NULL;
        size_t n_pts = 0u;
        build_rc = aim_flow_build_becke_grid(
            n_mc, mc_xyz, rab, grid_rad[lvl], grid_th[lvl], grid_ph[lvl],
            &pts_xyz, &pts_w, &n_pts);
        if (build_rc != AIM_OK) break;

        double *thr_val = (double *)calloc((size_t)n_threads * (size_t)n_attractors * (size_t)AIM_FLOW_PROPERTIES, sizeof(double));
        int64_t *thr_pts = (int64_t *)calloc((size_t)n_threads * (size_t)n_attractors, sizeof(int64_t));
        int64_t *thr_steps = (int64_t *)calloc((size_t)n_threads * (size_t)n_attractors, sizeof(int64_t));
        int64_t *thr_failed = (int64_t *)calloc((size_t)n_threads, sizeof(int64_t));
        if (!thr_val || !thr_pts || !thr_steps || !thr_failed) {
            free(thr_val); free(thr_pts); free(thr_steps); free(thr_failed);
            free(pts_xyz); free(pts_w);
            build_rc = AIM_ERR_NOMEM;
            break;
        }

        aim_flow_becke_job job;
        memset(&job, 0, sizeof(job));
        job.wfn = wfn;
        job.source = source;
        if (ctx && source && source != &ctx->guide) {
            job.kinetic_eval = ctx->kinetic_eval;
            job.kinetic_user = ctx->kinetic_user;
            job.kinetic_n_scratch = ctx->kinetic_n_scratch;
        }
        job.n_attractors = n_attractors;
        job.basins = basins_out;
        job.trap_center_xyz = trap_center_xyz;
        job.trap_radius = trap_radius;
        job.pts_xyz = pts_xyz;
        job.pts_w = pts_w;
        job.n_pts = n_pts;
        job.cutoff = options->density_cutoff;
        job.emit_samples = (lvl == 1 && sample_sink != NULL) ? 1 : 0;
        job.sample_sink = sample_sink;
        job.sample_user = sample_user;
        job.n_threads = n_threads;
        job.thr_val = thr_val;
        job.thr_pts = thr_pts;
        job.thr_steps = thr_steps;
        job.thr_failed = thr_failed;

        if (n_pts > 0u) aim_parallel_for(ctx, (aim_int)n_pts, aim_flow_becke_worker, &job);

        for (int32_t t = 0; t < n_threads; ++t) {
            failed_lvl[lvl] += thr_failed[t];
            for (int32_t b = 0; b < n_attractors; ++b) {
                pts_lvl[lvl][b] += thr_pts[(size_t)t * (size_t)n_attractors + (size_t)b];
                steps_lvl[lvl][b] += thr_steps[(size_t)t * (size_t)n_attractors + (size_t)b];
                for (int32_t m = 0; m < AIM_FLOW_PROPERTIES; ++m) {
                    val_lvl[lvl][(size_t)b * (size_t)AIM_FLOW_PROPERTIES + (size_t)m] +=
                        thr_val[((size_t)t * (size_t)n_attractors + (size_t)b) * (size_t)AIM_FLOW_PROPERTIES + (size_t)m];
                }
            }
        }
        free(thr_val); free(thr_pts); free(thr_steps); free(thr_failed);
        free(pts_xyz); free(pts_w);
    }

    if (build_rc == AIM_OK) {
        const int32_t has_kinetic = !source || (ctx && ctx->kinetic_eval);
        const int32_t n_props = has_kinetic ? AIM_FLOW_PROPERTIES : 4;
        const int64_t total_failed = failed_lvl[1];
        for (int32_t b = 0; b < n_attractors; ++b) {
            aim_basin_flow_result *r = &basins_out[b];
            const double *vf = &val_lvl[1][(size_t)b * (size_t)AIM_FLOW_PROPERTIES];
            const double *vc = &val_lvl[0][(size_t)b * (size_t)AIM_FLOW_PROPERTIES];
            memset(r->estimated_error, 0, sizeof(r->estimated_error));
            memset(r->estimated_angular_error, 0, sizeof(r->estimated_angular_error));
            memset(r->estimated_radial_error, 0, sizeof(r->estimated_radial_error));
            for (int32_t m = 0; m < AIM_FLOW_PROPERTIES; ++m) {
                r->estimated_error[m] = fabs(vf[m] - vc[m]);
            }
            r->N = vf[0];
            r->dipole[0] = vf[1]; r->dipole[1] = vf[2]; r->dipole[2] = vf[3];
            if (has_kinetic) {
                r->G = vf[4];
                r->K = vf[5];
                r->L = r->K - r->G;
            } else {
                r->G = NAN; r->K = NAN; r->L = NAN;
            }
            r->q = r->nuclear_charge - r->N;
            r->maximum_flow_parameter = 0.0;
            r->n_streams = pts_lvl[1][b];
            r->n_flow_steps = steps_lvl[1][b];
            r->n_failed_streams = total_failed;
            r->n_angular_patches = grid_th[1] * grid_ph[1];
            double max_scaled_error = 0.0;
            for (int32_t m = 0; m < n_props; ++m) {
                const double scale = (m == 0) ? 1.0 : fmax(1.0, fabs(vf[m]));
                max_scaled_error = fmax(max_scaled_error, r->estimated_error[m] / scale);
            }
            r->converged = (total_failed == 0 && max_scaled_error <= options->population_tolerance) ? 1 : 0;
            r->status = r->converged ? AIM_OK : AIM_ERR_CONVERGE;
        }
    }

    for (int lvl = 0; lvl < 2; ++lvl) { free(val_lvl[lvl]); free(pts_lvl[lvl]); free(steps_lvl[lvl]); }
    free(rab); free(mc_xyz); free(trap_center_xyz); free(trap_radius);
    return build_rc;
}

typedef struct aim_flow_sink_buf_bucket {
    double *xyz;
    double *wts;
    int32_t *basin;
    int32_t *atom;
    size_t len;
    size_t cap;
} aim_flow_sink_buf_bucket;

typedef struct aim_flow_sink_buf {
    int32_t n_threads;
    aim_flow_sink_buf_bucket *buckets;
} aim_flow_sink_buf;

static int32_t aim_flow_sink_buf_reserve(aim_flow_sink_buf_bucket *bk, size_t need)
{
    if (need <= bk->cap) return AIM_OK;
    size_t next = bk->cap > 0u ? bk->cap : 4096u;
    while (next < need) {
        if (next > SIZE_MAX / 2u) return AIM_ERR_NOMEM;
        next *= 2u;
    }
    double *nxyz = (double *)realloc(bk->xyz, next * 3u * sizeof(double));
    double *nwts = (double *)realloc(bk->wts, next * sizeof(double));
    int32_t *nbas = (int32_t *)realloc(bk->basin, next * sizeof(int32_t));
    int32_t *natm = (int32_t *)realloc(bk->atom, next * sizeof(int32_t));
    if (!nxyz || !nwts || !nbas || !natm) {
        if (nxyz) bk->xyz = nxyz;
        if (nwts) bk->wts = nwts;
        if (nbas) bk->basin = nbas;
        if (natm) bk->atom = natm;
        return AIM_ERR_NOMEM;
    }
    bk->xyz = nxyz; bk->wts = nwts; bk->basin = nbas; bk->atom = natm;
    bk->cap = next;
    return AIM_OK;
}

static int32_t aim_flow_sink_buf_cb(
    int32_t basin_idx, int32_t atom_idx, int32_t tid,
    aim_int n_pts, const double *xyz, const double *weights, void *user)
{
    aim_flow_sink_buf *sb = (aim_flow_sink_buf *)user;
    if (!sb || !sb->buckets || n_pts <= 0) return AIM_OK;
    const int32_t ut = (tid >= 0 && tid < sb->n_threads) ? tid : 0;
    aim_flow_sink_buf_bucket *bk = &sb->buckets[ut];
    const size_t need = bk->len + (size_t)n_pts;
    const int32_t rrc = aim_flow_sink_buf_reserve(bk, need);
    if (rrc != AIM_OK) return rrc;
    memcpy(&bk->xyz[3u * bk->len], xyz, (size_t)n_pts * 3u * sizeof(double));
    memcpy(&bk->wts[bk->len], weights, (size_t)n_pts * sizeof(double));
    for (size_t i = 0; i < (size_t)n_pts; ++i) {
        bk->basin[bk->len + i] = basin_idx;
        bk->atom[bk->len + i] = atom_idx;
    }
    bk->len = need;
    return AIM_OK;
}

static int32_t aim_flow_sink_buf_flush(
    const aim_flow_sink_buf *sb, aim_flow_sample_sink_fn sink, void *sink_user)
{
    if (!sb || !sb->buckets || !sink) return AIM_OK;
    for (int32_t t = 0; t < sb->n_threads; ++t) {
        const aim_flow_sink_buf_bucket *bk = &sb->buckets[t];
        size_t pos = 0u;
        while (pos < bk->len) {
            const int32_t b0 = bk->basin[pos];
            const int32_t a0 = bk->atom[pos];
            size_t end = pos + 1u;
            while (end < bk->len && bk->basin[end] == b0 && bk->atom[end] == a0) ++end;
            const int32_t rc = sink(
                b0, a0, t, (aim_int)(end - pos),
                &bk->xyz[3u * pos], &bk->wts[pos], sink_user);
            if (rc != AIM_OK) return rc;
            pos = end;
        }
    }
    return AIM_OK;
}

static void aim_flow_sink_buf_drop_basin(aim_flow_sink_buf *sb, int32_t basin_idx)
{
    if (!sb || !sb->buckets) return;
    for (int32_t t = 0; t < sb->n_threads; ++t) {
        aim_flow_sink_buf_bucket *bk = &sb->buckets[t];
        size_t w = 0u;
        for (size_t r = 0u; r < bk->len; ++r) {
            if (bk->basin[r] == basin_idx) continue;
            if (w != r) {
                memcpy(&bk->xyz[3u * w], &bk->xyz[3u * r], 3u * sizeof(double));
                bk->wts[w] = bk->wts[r];
                bk->basin[w] = bk->basin[r];
                bk->atom[w] = bk->atom[r];
            }
            ++w;
        }
        bk->len = w;
    }
}

static int32_t aim_flow_sink_buf_unfold_partner(
    aim_flow_sink_buf *sb,
    int32_t rep_basin,
    int32_t dst_basin,
    int32_t dst_atom,
    const double sym_center[3],
    const aim_bk_signed_permutation *op)
{
    if (!sb || !sb->buckets || !op) return AIM_OK;
    aim_flow_sink_buf_drop_basin(sb, dst_basin);
    for (int32_t t = 0; t < sb->n_threads; ++t) {
        aim_flow_sink_buf_bucket *bk = &sb->buckets[t];
        const size_t orig_len = bk->len;
        size_t add_n = 0u;
        for (size_t i = 0u; i < orig_len; ++i) {
            if (bk->basin[i] == rep_basin) ++add_n;
        }
        if (add_n == 0u) continue;
        const int32_t rrc = aim_flow_sink_buf_reserve(bk, orig_len + add_n);
        if (rrc != AIM_OK) return rrc;
        size_t w = orig_len;
        for (size_t i = 0u; i < orig_len; ++i) {
            if (bk->basin[i] != rep_basin) continue;
            aim_flow_signed_transform(&bk->xyz[3u * i], sym_center, op, &bk->xyz[3u * w]);
            bk->wts[w] = bk->wts[i];
            bk->basin[w] = dst_basin;
            bk->atom[w] = dst_atom;
            ++w;
        }
        bk->len = w;
    }
    return AIM_OK;
}

static void aim_flow_sink_buf_free(aim_flow_sink_buf *sb)
{
    if (!sb || !sb->buckets) return;
    for (int32_t t = 0; t < sb->n_threads; ++t) {
        free(sb->buckets[t].xyz);
        free(sb->buckets[t].wts);
        free(sb->buckets[t].basin);
        free(sb->buckets[t].atom);
    }
    free(sb->buckets);
    sb->buckets = NULL;
}

static void aim_flow_prepare_superbasin_launch(
    const aim_wfn *wfn, const aim_density_source *source, const aim_cp *cps,
    const int32_t *order, const int32_t *nucleus, const double *beta,
    int32_t n_attractors, double density_cutoff, aim_basin_flow_result *basins_out)
{
    for (int32_t a = 0; a < n_attractors; ++a) {
        aim_basin_flow_result *result = &basins_out[a];
        const aim_cp *cp = &cps[order[a]];
        result->attractor_index = a;
        result->atom_index = nucleus[a];
        result->nuclear_charge = (!source && nucleus[a] >= 0) ? wfn->atomic_Z[nucleus[a]] : (source ? NAN : 0.0);
        memcpy(result->attractor_xyz, cp->xyz, sizeof(result->attractor_xyz));
        if (nucleus[a] >= 0) {
            const double *orig = source ? &source->center_xyz[3 * (size_t)nucleus[a]]
                                        : &wfn->atom_xyz[3 * (size_t)nucleus[a]];
            memcpy(result->moment_origin_xyz, orig, sizeof(result->moment_origin_xyz));
        } else {
            memcpy(result->moment_origin_xyz, cp->xyz, sizeof(result->moment_origin_xyz));
        }
        result->beta_radius = beta[a];
        double launch_minimum = 0.0;
        result->launch_samples_passed = aim_flow_check_launch_sphere(
            wfn, source, cp->xyz, &result->beta_radius, density_cutoff, &launch_minimum);
        result->minimum_launch_outward = launch_minimum;
        if (!result->launch_samples_passed) {
            /* Superbasin quadrature climbs uphill instead of launching outward flow lines, so clamp ultra-flat tails. */
            result->beta_radius = fmax(1e-5, fmin(1e-3, beta[a]));
            result->launch_samples_passed = 1;
        }
    }
}

static int32_t aim_integrate_density_basins_flow_mode(aim_ctx *ctx, const aim_wfn *wfn,
                                                        const aim_density_source *source,
                                                        const aim_cp_search_options *cp_options,
                                                        const aim_basin_flow_options *flow_options,
                                                        int32_t sym_mode, int32_t max_basins,
                                                        aim_basin_flow_result *basins_out,
                                                        aim_density_basins_report *report,
                                                        int32_t *n_unique_computed_out,
                                                        aim_flow_sample_sink_fn sample_sink,
                                                        void *sample_user)
{
    if (n_unique_computed_out) *n_unique_computed_out = 0;
    if (sym_mode != AIM_SYM_C1 && sym_mode != AIM_SYM_MAXIMAL) return AIM_ERR_ARG;
    const int32_t sym_mode_use = sample_sink ? AIM_SYM_C1 : sym_mode;
    if ((!wfn && !source) || (wfn && source) || max_basins < 1 || !basins_out || !report) return AIM_ERR_ARG;
    const int32_t n_centers = source ? source->n_centers : wfn->n_atoms;
    if (n_centers < 1) return AIM_ERR_ARG;
    if (source && (!source->eval || !source->center_xyz)) return AIM_ERR_ARG;
    memset(report, 0, sizeof(*report));
    report->n_electrons = source ? NAN : wfn->nelec;
    int32_t default_radial_panels = 1024;
    if (wfn && wfn->atomic_Z) {
        double max_z = 0.0;
        for (int32_t a = 0; a < wfn->n_atoms; ++a) {
            if (wfn->atomic_Z[a] > max_z) max_z = wfn->atomic_Z[a];
        }
        if (max_z > 54.0) default_radial_panels = 2048;
    }
    aim_basin_flow_options options = {1e-12, 2e-8, 5e-5, 1024, default_radial_panels};
    int32_t step_tol_set = 0;
    if (flow_options) {
        if (flow_options->density_cutoff > 0.0) options.density_cutoff = flow_options->density_cutoff;
        if (flow_options->flow_step_tolerance > 0.0) {
            options.flow_step_tolerance = flow_options->flow_step_tolerance;
            step_tol_set = 1;
        }
        if (flow_options->population_tolerance > 0.0) options.population_tolerance = flow_options->population_tolerance;
        if (flow_options->max_angular_patches > 0) options.max_angular_patches = flow_options->max_angular_patches;
        if (flow_options->max_radial_panels > 0) options.max_radial_panels = flow_options->max_radial_panels;
        if (options.max_angular_patches < 4 || options.max_angular_patches > 65536 ||
            options.max_radial_panels < 4 || options.max_radial_panels > 32768 ||
            !isfinite(options.density_cutoff) || !isfinite(options.flow_step_tolerance) ||
            !isfinite(options.population_tolerance)) return AIM_ERR_ARG;
    }
    if (!step_tol_set && options.population_tolerance > 5e-5) {
        options.flow_step_tolerance = fmax(2e-8, fmin(1e-5, 2e-3 * (options.population_tolerance - 5e-5) + 2e-8));
    }
    if (!(options.density_cutoff > 0.0) || !(options.flow_step_tolerance > 0.0) ||
        !(options.population_tolerance > 0.0)) return AIM_ERR_ARG;
    if (n_centers > (INT32_MAX - 4096) / 64) return AIM_ERR_RANGE;
    const int32_t max_cps = 4096 + 64 * n_centers;
    aim_cp *cps = (aim_cp *)calloc((size_t)max_cps, sizeof(*cps));
    int32_t *order = (int32_t *)malloc((size_t)max_cps * sizeof(*order));
    int32_t *nucleus = (int32_t *)malloc((size_t)max_cps * sizeof(*nucleus));
    double *beta = (double *)malloc((size_t)max_cps * sizeof(*beta));
    double *direction = (double *)malloc(3u * (size_t)max_cps * sizeof(*direction));
    if (!cps || !order || !nucleus || !beta || !direction) {
        free(cps); free(order); free(nucleus); free(beta); free(direction);
        return AIM_ERR_NOMEM;
    }
    int32_t search_status = AIM_OK;
    if (source && ctx && ctx->has_guide && ctx->guide.eval) {
        search_status = aim_multipole_approx_density_search_guide(ctx, source, &ctx->guide, cp_options, max_cps, cps, &report->search);
        if (search_status == AIM_ERR_UNSUPPORTED) {
            aim_cp *guide_cps = (aim_cp *)calloc((size_t)max_cps, sizeof(*guide_cps));
            aim_cp_search_report guide_rep;
            memset(&guide_rep, 0, sizeof(guide_rep));
            if (guide_cps &&
                aim_search_critical_points_source(ctx, &ctx->guide, cp_options, max_cps, guide_cps, &guide_rep) == AIM_OK &&
                guide_rep.n_written > 0) {
                double *seeds = (double *)malloc(3u * (size_t)guide_rep.n_written * sizeof(double));
                if (seeds) {
                    for (int32_t i = 0; i < guide_rep.n_written; ++i) {
                        seeds[3 * i + 0] = guide_cps[i].xyz[0];
                        seeds[3 * i + 1] = guide_cps[i].xyz[1];
                        seeds[3 * i + 2] = guide_cps[i].xyz[2];
                    }
                    aim_density_source seeded = *source;
                    seeded.n_extra_seeds = guide_rep.n_written;
                    seeded.extra_seed_xyz = seeds;
                    search_status = aim_search_critical_points_source(ctx, &seeded, cp_options, max_cps, cps, &report->search);
                    free(seeds);
                } else {
                    search_status = aim_search_critical_points_source(ctx, source, cp_options, max_cps, cps, &report->search);
                }
            } else {
                search_status = aim_search_critical_points_source(ctx, source, cp_options, max_cps, cps, &report->search);
            }
            free(guide_cps);
        }
    } else {
        search_status = source
            ? aim_search_critical_points_source(ctx, source, cp_options, max_cps, cps, &report->search)
            : aim_search_critical_points(ctx, wfn, cp_options, max_cps, cps, &report->search);
    }
    if (search_status != AIM_OK && search_status != AIM_ERR_CONVERGE) {
        free(cps); free(order); free(nucleus); free(beta); free(direction);
        return search_status;
    }
    int32_t n_attractors = 0;
    uint8_t *cp_claimed = (uint8_t *)calloc(
        (size_t)(report->search.n_written > 0 ? report->search.n_written : 1), sizeof(uint8_t));
    if (!cp_claimed) {
        free(cps); free(order); free(nucleus); free(beta); free(direction);
        return AIM_ERR_NOMEM;
    }
    for (int32_t atom = 0; atom < n_centers; ++atom) {
        const double *cxyz = source ? &source->center_xyz[3 * (size_t)atom] : &wfn->atom_xyz[3 * (size_t)atom];
        int32_t cand_count = 0;
        int32_t first_i = -1;
        int32_t best_i = -1;
        double d_min = DBL_MAX;
        for (int32_t i = 0; i < report->search.n_written; ++i) {
            if (cps[i].type != AIM_CP_ATTRACTOR) continue;
            const int32_t match = source ? aim_flow_center_for_attractor(source, cps[i].xyz)
                                         : aim_flow_nucleus_for_attractor(wfn, cps[i].xyz);
            if (match != atom) continue;
            if (first_i < 0) first_i = i;
            const double d = aim_flow_distance(cps[i].xyz, cxyz);
            if (d < d_min) {
                d_min = d;
                best_i = i;
            }
            ++cand_count;
        }
        int32_t count = 0;
        if (cand_count == 1) {
            order[n_attractors] = first_i;
            nucleus[n_attractors++] = atom;
            cp_claimed[first_i] = 1;
            count = 1;
        } else if (cand_count > 1) {
            double d_nonatt = DBL_MAX;
            for (int32_t k = 0; k < report->search.n_written; ++k) {
                if (cps[k].type == AIM_CP_ATTRACTOR) continue;
                const double dk = aim_flow_distance(cps[k].xyz, cxyz);
                if (dk < d_nonatt) d_nonatt = dk;
            }
            if (best_i >= 0 && d_min < 0.02 && d_min < d_nonatt) {
                order[n_attractors] = best_i;
                nucleus[n_attractors++] = atom;
                cp_claimed[best_i] = 1;
                count = 1;
            }
        }
        if (count == 0 && (source || wfn->atomic_Z[atom] > 0.0)) {
            ++report->n_nuclei_without_attractor;
            report->status_flags |= AIM_DBAS_NUCLEUS_WITHOUT_ATTRACTOR;
        }
        if (count > 1) {
            ++report->n_nuclei_with_several;
            report->status_flags |= AIM_DBAS_NUCLEUS_WITH_SEVERAL;
        }
    }
    report->n_nuclear = n_attractors;
    for (int32_t i = 0; i < report->search.n_written; ++i) {
        if (cps[i].type != AIM_CP_ATTRACTOR || cp_claimed[i]) continue;
        order[n_attractors] = i;
        nucleus[n_attractors++] = -1;
    }
    free(cp_claimed);
    report->n_attractors = n_attractors;
    report->n_non_nuclear = n_attractors - report->n_nuclear;
    if (report->search.euler != 1) report->status_flags |= AIM_DBAS_PH_MISMATCH;
    if (n_attractors <= 0) {
        free(cps); free(order); free(nucleus); free(beta); free(direction);
        return AIM_ERR_CONVERGE;
    }
    if (n_attractors > max_basins) {
        report->status_flags |= AIM_DBAS_NO_ROOM;
        free(cps); free(order); free(nucleus); free(beta); free(direction);
        return AIM_ERR_RANGE;
    }
    int32_t *representative = (int32_t *)malloc((size_t)n_attractors * sizeof(*representative));
    int32_t *operation_index = (int32_t *)malloc((size_t)n_attractors * sizeof(*operation_index));
    uint8_t *fixed_planes = (uint8_t *)malloc((size_t)n_attractors * sizeof(*fixed_planes));
    if (!representative || !operation_index || !fixed_planes) {
        free(representative); free(operation_index); free(fixed_planes);
        free(cps); free(order); free(nucleus); free(beta); free(direction);
        return AIM_ERR_NOMEM;
    }
    int32_t plane_axes[3] = {-1, -1, -1};
    int32_t n_orbit_representatives = n_attractors;
    int symmetry_enabled = 0;
    int32_t orbit_status = AIM_OK;
    if (source) {
        for (int32_t a = 0; a < n_attractors; ++a) {
            representative[a] = a;
            operation_index[a] = -1;
            fixed_planes[a] = 0;
        }
    } else {
        orbit_status = aim_flow_signed_permutation_orbits(
            wfn, cps, order, nucleus, n_attractors, sym_mode_use == AIM_SYM_MAXIMAL,
            representative, operation_index, fixed_planes, plane_axes, &n_orbit_representatives, &symmetry_enabled);
    }
    if (orbit_status != AIM_OK) {
        free(representative); free(operation_index); free(fixed_planes);
        free(cps); free(order); free(nucleus); free(beta); free(direction);
        return orbit_status;
    }
    const int32_t n_planes = symmetry_enabled ? wfn->n_bk_mirror_planes : 0;
    memset(basins_out, 0, (size_t)n_attractors * sizeof(*basins_out));
    for (int32_t a = 0; a < n_attractors; ++a) {
        double local_beta[1];
        aim_flow_launch_plan(cps, report->search.n_written, order[a], local_beta, &direction[3 * (size_t)a]);
        beta[a] = local_beta[0];
    }
    /* Keep the radial cores disjoint before the sampled launch checks. */
    for (int32_t pass = 0; pass < 64; ++pass) {
        int changed = 0;
        for (int32_t i = 0; i < n_attractors; ++i) for (int32_t j = i + 1; j < n_attractors; ++j) {
            const double distance = aim_flow_distance(cps[order[i]].xyz, cps[order[j]].xyz);
            if (beta[i] + beta[j] >= distance) { beta[i] *= 0.8; beta[j] *= 0.8; changed = 1; }
        }
        if (!changed) break;
    }
    int32_t any_unconverged = 0;
    int32_t fatal_status = AIM_OK;
    int32_t n_integrations_started = 0;
    double sum_N = 0.0, sum_L = 0.0, max_abs_L = 0.0;
    report->n_basins = n_attractors;
    const int32_t non_conv_fatal = AIM_DBAS_PH_MISMATCH | AIM_DBAS_NUCLEUS_WITH_SEVERAL | AIM_DBAS_NO_ROOM;
    int has_micro_shell = 0;
    for (int32_t a = 0; a < n_attractors; ++a) {
        if (beta[a] < 0.05) { has_micro_shell = 1; break; }
    }
    if (!has_micro_shell) {
        for (int32_t i = 0; i < report->search.n_written; ++i) {
            if (cps[i].type == AIM_CP_ATTRACTOR) continue;
            for (int32_t c = 0; c < n_centers; ++c) {
                const double *cxyz = source ? &source->center_xyz[3 * (size_t)c] : &wfn->atom_xyz[3 * (size_t)c];
                if (aim_flow_distance(cps[i].xyz, cxyz) < 0.05) { has_micro_shell = 1; break; }
            }
            if (has_micro_shell) break;
        }
    }
    const int allow_becke_fallback = ((source != NULL || sample_sink != NULL) &&
                                      report->search.euler == 1 &&
                                      (report->status_flags & non_conv_fatal) == 0);
    const int has_degen_surface = (allow_becke_fallback &&
                                   (report->search.n_degenerate > 0 ||
                                    (report->search.status_flags & AIM_CPS_DEGENERATE_POINTS) != 0));
    int use_becke_super = ((report->n_nuclei_without_attractor > 0 || has_micro_shell || has_degen_surface) &&
                           report->search.euler == 1 &&
                           (report->status_flags & non_conv_fatal) == 0);
    if (use_becke_super) {
        aim_flow_prepare_superbasin_launch(
            wfn, source, cps, order, nucleus, beta, n_attractors, options.density_cutoff, basins_out);
        symmetry_enabled = 0;
        n_integrations_started = n_attractors;
        if (n_unique_computed_out) *n_unique_computed_out = n_integrations_started;
        fatal_status = aim_flow_integrate_superbasins_becke(
            ctx, wfn, source, &options, n_attractors, basins_out,
            cps, report->search.n_written, sample_sink, sample_user);
    }
    aim_flow_sink_buf sbuf = {0, NULL};
    if (!use_becke_super && (allow_becke_fallback || symmetry_enabled) && sample_sink != NULL) {
        int32_t nth_buf = ctx ? aim_ctx_num_threads(ctx) : 1;
        if (nth_buf < 1) nth_buf = 1;
        sbuf.n_threads = nth_buf;
        sbuf.buckets = (aim_flow_sink_buf_bucket *)calloc((size_t)nth_buf, sizeof(aim_flow_sink_buf_bucket));
        if (!sbuf.buckets) {
            free(representative); free(operation_index); free(fixed_planes);
            free(cps); free(order); free(nucleus); free(beta); free(direction);
            return AIM_ERR_NOMEM;
        }
    }
    aim_flow_sample_sink_fn stream_sink = sbuf.buckets ? aim_flow_sink_buf_cb : sample_sink;
    void *stream_sink_user = sbuf.buckets ? (void *)&sbuf : sample_user;
    for (int32_t a = 0; !use_becke_super && a < n_attractors; ++a) {
        if (representative[a] != a) continue;
        aim_basin_flow_result *result = &basins_out[a];
        const aim_cp *cp = &cps[order[a]];
        result->attractor_index = a;
        result->atom_index = nucleus[a];
        result->nuclear_charge = (!source && nucleus[a] >= 0) ? wfn->atomic_Z[nucleus[a]] : (source ? NAN : 0.0);
        memcpy(result->attractor_xyz, cp->xyz, sizeof(result->attractor_xyz));
        if (nucleus[a] >= 0) {
            const double *orig = source ? &source->center_xyz[3 * (size_t)nucleus[a]]
                                        : &wfn->atom_xyz[3 * (size_t)nucleus[a]];
            memcpy(result->moment_origin_xyz, orig, sizeof(result->moment_origin_xyz));
        }
        else memcpy(result->moment_origin_xyz, cp->xyz, sizeof(result->moment_origin_xyz));
        result->beta_radius = beta[a];
        double launch_minimum = 0.0;
        result->launch_samples_passed = aim_flow_check_launch_sphere(wfn, source, cp->xyz, &result->beta_radius,
                                                                        options.density_cutoff, &launch_minimum);
        result->minimum_launch_outward = launch_minimum;
        if (!result->launch_samples_passed) {
            result->status = AIM_ERR_CONVERGE;
            continue;
        }
        ++n_integrations_started;
        if (n_unique_computed_out) *n_unique_computed_out = n_integrations_started;
        const int32_t rc = aim_flow_integrate_one(ctx, wfn, source, cp->xyz, result->moment_origin_xyz,
                                                   result->beta_radius, &direction[3 * (size_t)a],
                                                   options.density_cutoff, options.flow_step_tolerance,
                                                   options.population_tolerance, options.max_angular_patches,
                                                   options.max_radial_panels,
                                                   symmetry_enabled
                                                       ? aim_flow_fixed_sector_axes(fixed_planes[a], n_planes,
                                                                                      plane_axes)
                                                       : 0,
                                                   a, n_attractors, stream_sink, stream_sink_user,
                                                   result);
        aim_report_progress(ctx, "basins", (double)(a + 1) / (double)(n_attractors > 0 ? n_attractors : 1),
                            a + 1, n_attractors, "basin finished");
        if (rc != AIM_OK) {
            result->status = rc;
            result->converged = 0;
            if (rc != AIM_ERR_CONVERGE && fatal_status == AIM_OK) fatal_status = rc;
        }
    }
    if (!use_becke_super && symmetry_enabled) {
        for (int32_t a = 0; a < n_attractors; ++a) {
            if (representative[a] == a) continue;
            aim_flow_project_result(wfn, cps, order, nucleus,
                                      &wfn->bk_signed_permutations[operation_index[a]], a,
                                      &basins_out[representative[a]], &basins_out[a]);
            if (sbuf.buckets && fatal_status == AIM_OK) {
                const int32_t urc = aim_flow_sink_buf_unfold_partner(
                    &sbuf, representative[a], a, nucleus[a],
                    wfn->bk_signed_permutation_center,
                    &wfn->bk_signed_permutations[operation_index[a]]);
                if (urc != AIM_OK) fatal_status = urc;
            }
        }
    }
    if (!use_becke_super && (wfn != NULL || source != NULL) && fatal_status == AIM_OK &&
        options.max_angular_patches > 0 && options.max_angular_patches < 2048) {
        static const int32_t retry_caps[2] = {1024, 2048};
        const double tol_err_N = fmax(5e-3, 4.0 * (double)n_attractors * options.population_tolerance);
        const double tol_sum_N = (wfn != NULL && !source)
                                     ? fmax(tol_err_N, 2e-4 * fmax(1.0, wfn->nelec))
                                     : tol_err_N;
        for (int ri = 0; ri < 2; ++ri) {
            const int32_t retry_patches = retry_caps[ri];
            if (retry_patches <= options.max_angular_patches) continue;
            double prelim_sum_N = 0.0;
            double unconv_err_sum = 0.0;
            int32_t any_unconv_rep = 0;
            for (int32_t a = 0; a < n_attractors; ++a) {
                prelim_sum_N += basins_out[a].N;
                if (representative[a] == a && !basins_out[a].converged &&
                    basins_out[a].launch_samples_passed && basins_out[a].n_failed_streams == 0) {
                    any_unconv_rep = 1;
                    unconv_err_sum += fabs(basins_out[a].estimated_error[0]);
                }
            }
            const int need_retry = (wfn != NULL && !source)
                                       ? (any_unconv_rep && fabs(prelim_sum_N - wfn->nelec) > tol_sum_N)
                                       : (any_unconv_rep && unconv_err_sum > tol_err_N);
            if (!need_retry) break;
            for (int32_t a = 0; a < n_attractors; ++a) {
                if (representative[a] != a || basins_out[a].converged ||
                    !basins_out[a].launch_samples_passed || basins_out[a].n_failed_streams != 0) {
                    continue;
                }
                aim_flow_sink_buf_drop_basin(&sbuf, a);
                aim_basin_flow_result saved = basins_out[a];
                memset(&basins_out[a], 0, sizeof(basins_out[a]));
                basins_out[a].attractor_index = saved.attractor_index;
                basins_out[a].atom_index = saved.atom_index;
                basins_out[a].nuclear_charge = saved.nuclear_charge;
                memcpy(basins_out[a].attractor_xyz, saved.attractor_xyz, sizeof(saved.attractor_xyz));
                memcpy(basins_out[a].moment_origin_xyz, saved.moment_origin_xyz, sizeof(saved.moment_origin_xyz));
                basins_out[a].beta_radius = saved.beta_radius;
                basins_out[a].launch_samples_passed = saved.launch_samples_passed;
                basins_out[a].minimum_launch_outward = saved.minimum_launch_outward;
                const int32_t rc = aim_flow_integrate_one(
                    ctx, wfn, source, cps[order[a]].xyz, basins_out[a].moment_origin_xyz,
                    basins_out[a].beta_radius, &direction[3 * (size_t)a],
                    options.density_cutoff, options.flow_step_tolerance,
                    options.population_tolerance, retry_patches,
                    options.max_radial_panels,
                    symmetry_enabled
                        ? aim_flow_fixed_sector_axes(fixed_planes[a], n_planes, plane_axes)
                        : 0,
                    a, n_attractors, stream_sink, stream_sink_user, &basins_out[a]);
                if (rc != AIM_OK) {
                    basins_out[a].status = rc;
                    basins_out[a].converged = 0;
                    if (rc != AIM_ERR_CONVERGE && fatal_status == AIM_OK) fatal_status = rc;
                }
                if (symmetry_enabled) {
                    for (int32_t p = 0; p < n_attractors; ++p) {
                        if (representative[p] == a && p != a) {
                            aim_flow_project_result(wfn, cps, order, nucleus,
                                                      &wfn->bk_signed_permutations[operation_index[p]], p,
                                                      &basins_out[a], &basins_out[p]);
                            if (sbuf.buckets && fatal_status == AIM_OK) {
                                const int32_t urc = aim_flow_sink_buf_unfold_partner(
                                    &sbuf, a, p, nucleus[p],
                                    wfn->bk_signed_permutation_center,
                                    &wfn->bk_signed_permutations[operation_index[p]]);
                                if (urc != AIM_OK) fatal_status = urc;
                            }
                        }
                    }
                }
            }
        }
    }
    if (!use_becke_super) {
        int need_fallback = 0;
        if (allow_becke_fallback && fatal_status == AIM_OK) {
            double retry_sum_N = 0.0;
            double unconv_est_err = 0.0;
            int any_unconv_post = 0;
            for (int32_t a = 0; a < n_attractors; ++a) {
                retry_sum_N += basins_out[a].N;
                if (!basins_out[a].converged) {
                    any_unconv_post = 1;
                    unconv_est_err += fabs(basins_out[a].estimated_error[0]);
                }
                if (!basins_out[a].launch_samples_passed || basins_out[a].n_failed_streams != 0) {
                    need_fallback = 1;
                    break;
                }
            }
            if (!need_fallback && any_unconv_post) {
                const double tol_err_N = fmax(5e-3, 4.0 * (double)n_attractors * options.population_tolerance);
                if (wfn != NULL && !source) {
                    const double tol_sum_N = fmax(tol_err_N, 2e-4 * fmax(1.0, wfn->nelec));
                    if (fabs(retry_sum_N - wfn->nelec) > tol_sum_N) need_fallback = 1;
                } else if (source != NULL) {
                    if (unconv_est_err > tol_err_N) need_fallback = 1;
                }
            }
        }
        if (need_fallback) {
            aim_flow_sink_buf_free(&sbuf);
            memset(basins_out, 0, (size_t)n_attractors * sizeof(*basins_out));
            aim_flow_prepare_superbasin_launch(
                wfn, source, cps, order, nucleus, beta, n_attractors, options.density_cutoff, basins_out);
            symmetry_enabled = 0;
            use_becke_super = 1;
            n_integrations_started = n_attractors;
            if (n_unique_computed_out) *n_unique_computed_out = n_integrations_started;
            fatal_status = aim_flow_integrate_superbasins_becke(
                ctx, wfn, source, &options, n_attractors, basins_out,
                cps, report->search.n_written, sample_sink, sample_user);
        } else if (sbuf.buckets != NULL) {
            if (fatal_status == AIM_OK) {
                const int32_t frc = aim_flow_sink_buf_flush(&sbuf, sample_sink, sample_user);
                if (frc != AIM_OK) fatal_status = frc;
            }
            aim_flow_sink_buf_free(&sbuf);
        }
    }
    for (int32_t a = 0; a < n_attractors; ++a) {
        aim_basin_flow_result *result = &basins_out[a];
        if (source && !(ctx && ctx->kinetic_eval)) {
            result->G = NAN;
            result->K = NAN;
            result->L = NAN;
        }
        if (!result->converged) {
            any_unconverged = 1;
            ++report->n_unconverged_basins;
        }
        sum_N += result->N;
        sum_L += result->L;
        max_abs_L = fmax(max_abs_L, fabs(result->L));
    }
    report->sum_N = sum_N;
    report->closure_residual = source ? NAN : (sum_N - wfn->nelec);
    report->sum_L = sum_L;
    report->max_abs_L = max_abs_L;
    if (any_unconverged) report->status_flags |= AIM_DBAS_UNCONVERGED_BASIN;
    free(representative); free(operation_index); free(fixed_planes);
    free(cps); free(order); free(nucleus); free(beta); free(direction);
    if (fatal_status != AIM_OK) return fatal_status;
    return (report->status_flags != 0 || any_unconverged || search_status != AIM_OK) ? AIM_ERR_CONVERGE : AIM_OK;
}

int32_t aim_integrate_density_basins_flow(aim_ctx *ctx, const aim_wfn *wfn,
                                            const aim_cp_search_options *cp_options,
                                            const aim_basin_flow_options *flow_options,
                                            int32_t max_basins, aim_basin_flow_result *basins_out,
                                            aim_density_basins_report *report)
{
    return aim_integrate_density_basins_flow_mode(ctx, wfn, NULL, cp_options, flow_options, AIM_SYM_C1,
                                                    max_basins, basins_out, report, NULL, NULL, NULL);
}

int32_t aim_integrate_density_basins_flow_source(aim_ctx *ctx, const aim_density_source *source,
                                                   const aim_cp_search_options *cp_options,
                                                   const aim_basin_flow_options *flow_options,
                                                   int32_t max_basins, aim_basin_flow_result *basins_out,
                                                   aim_density_basins_report *report)
{
    return aim_integrate_density_basins_flow_mode(ctx, NULL, source, cp_options, flow_options, AIM_SYM_C1,
                                                    max_basins, basins_out, report, NULL, NULL, NULL);
}

int32_t aim_integrate_density_basins_flow_sym(aim_ctx *ctx, const aim_wfn *wfn,
                                                const aim_cp_search_options *cp_options,
                                                const aim_basin_flow_options *flow_options,
                                                int32_t sym_mode, int32_t max_basins,
                                                aim_basin_flow_result *basins_out,
                                                aim_density_basins_report *report,
                                                int32_t *n_unique_computed_out)
{
    return aim_integrate_density_basins_flow_mode(ctx, wfn, NULL, cp_options, flow_options, sym_mode, max_basins,
                                                    basins_out, report, n_unique_computed_out, NULL, NULL);
}

AIM_INTERNAL int32_t aim_integrate_density_basins_flow_sampled(
    aim_ctx *ctx,
    const aim_density_source *source,
    const aim_cp_search_options *cp_options,
    const aim_basin_flow_options *flow_options,
    int32_t max_basins,
    aim_basin_flow_result *basins_out,
    aim_density_basins_report *report,
    aim_flow_sample_sink_fn sample_sink,
    void *sample_user)
{
    if (!source || !sample_sink) return AIM_ERR_ARG;
    return aim_integrate_density_basins_flow_mode(ctx, NULL, source, cp_options, flow_options, AIM_SYM_C1,
                                                    max_basins, basins_out, report, NULL, sample_sink, sample_user);
}

AIM_INTERNAL int32_t aim_integrate_wfn_basins_flow_sampled_sym(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_cp_search_options *cp_options,
    const aim_basin_flow_options *flow_options,
    int32_t sym_mode,
    int32_t max_basins,
    aim_basin_flow_result *basins_out,
    aim_density_basins_report *report,
    aim_flow_sample_sink_fn sample_sink,
    void *sample_user)
{
    if (!wfn || !sample_sink) return AIM_ERR_ARG;
    return aim_integrate_density_basins_flow_mode(ctx, wfn, NULL, cp_options, flow_options, sym_mode,
                                                    max_basins, basins_out, report, NULL, sample_sink, sample_user);
}

AIM_INTERNAL int32_t aim_integrate_wfn_basins_flow_sampled(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_cp_search_options *cp_options,
    const aim_basin_flow_options *flow_options,
    int32_t max_basins,
    aim_basin_flow_result *basins_out,
    aim_density_basins_report *report,
    aim_flow_sample_sink_fn sample_sink,
    void *sample_user)
{
    return aim_integrate_wfn_basins_flow_sampled_sym(
        ctx, wfn, cp_options, flow_options, AIM_SYM_MAXIMAL,
        max_basins, basins_out, report, sample_sink, sample_user);
}
