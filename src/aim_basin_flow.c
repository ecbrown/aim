/*
 * Biegler-Koenig natural-flow coordinates for AIM basins.
 *
 * A basin is split into a radial core inside a beta sphere and the exterior
 * tube swept out by reverse density-gradient trajectories. The tube Jacobian
 * is integrated from div(v); radial and angular cubature are adaptive within
 * explicit budgets, and reductions are folded in fixed index order after
 * parallel stream evaluation.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"

#if defined(_MSC_VER) && !defined(__clang__)
#  include <intrin.h>
#else
#  include <stdatomic.h>
#endif

enum { AIM_FLOW_BASE_PROPERTIES = 6, AIM_FLOW_DIM = 11, AIM_FLOW_PROPERTIES = 7, AIM_BECKE_BATCH = 64,
       AIM_FLOW_ANGULAR_ORDER = 7, AIM_FLOW_REFINE_BATCH = 8, AIM_FLOW_DENSE_MAX_SEGMENTS = 128,
       AIM_FLOW_DENSE_MAX_SAMPLES = 3 * AIM_FLOW_DENSE_MAX_SEGMENTS + 1 };

static const double aim_flow_axis_angle = 1e-10;       /* the smallest angle from a straight bond path at which a line is traced */

/* The flow of a line beyond the density cutoff, down to densities that underflow: the direction of the gradient comes from
 * ln(rho), the parameter of the line is the logarithm of the distance, and 1/r takes the place of the density that ends it. */
typedef struct aim_flow_far {
    const int32_t *group;     /* the distinct (centre, exponent) of each primitive */
    const int32_t *lead;
    int32_t n_group;
    double origin[3];         /* the centre of the nuclear charge */
    double *scratch;          /* [4 nao + n_group] */
} aim_flow_far;

typedef struct aim_flow_state {
    const aim_wfn *wfn;
    const aim_density_source *source;
    aim_kinetic_eval_fn kinetic_eval;
    void *kinetic_user;
    double *kinetic_scratch;
    const double *origin;
    double *scratch;
    double *maxwell_scratch;
    int32_t scalar_bie_enabled;      /* 0: no field energy; 1: up to the density cutoff; 2: with the exterior */
    const aim_flow_far *far_field;   /* NULL inside the density cutoff */
} aim_flow_state;

typedef struct aim_flow_bounded_source {
    const aim_density_source *base;
    double lo[3];
    double hi[3];
#if defined(_MSC_VER) && !defined(__clang__)
    volatile long outside_cell;
    volatile long line_lost;
#else
    atomic_int outside_cell;       /* a point outside was asked for and refused */
    atomic_int line_lost;          /* a line of the flow ended at the wall of the cell */
#endif
} aim_flow_bounded_source;

static int aim_flow_point_in_cell(const double xyz[3], const double lo[3], const double hi[3])
{
    if (!xyz || !lo || !hi) return 0;
    for (int32_t d = 0; d < 3; ++d) {
        if (!isfinite(xyz[d]) || xyz[d] < lo[d] || xyz[d] > hi[d]) return 0;
    }
    return 1;
}

static void aim_flow_bounded_mark_outside(aim_flow_bounded_source *bounded)
{
#if defined(_MSC_VER) && !defined(__clang__)
    (void)_InterlockedExchange(&bounded->outside_cell, 1L);
#else
    atomic_store_explicit(&bounded->outside_cell, 1, memory_order_relaxed);
#endif
}

static int aim_flow_bounded_left_cell(const aim_flow_bounded_source *bounded)
{
#if defined(_MSC_VER) && !defined(__clang__)
    return _InterlockedCompareExchange((volatile long *)&bounded->outside_cell, 0L, 0L) != 0L;
#else
    return atomic_load_explicit(&bounded->outside_cell, memory_order_relaxed) != 0;
#endif
}

static int aim_flow_bounded_line_lost(const aim_flow_bounded_source *bounded)
{
#if defined(_MSC_VER) && !defined(__clang__)
    return _InterlockedCompareExchange((volatile long *)&bounded->line_lost, 0L, 0L) != 0L;
#else
    return atomic_load_explicit(&bounded->line_lost, memory_order_relaxed) != 0;
#endif
}

static int32_t aim_flow_bounded_source_eval(void *user, const double xyz[3], int32_t deriv_order,
                                             double *scratch, double *rho, double grad[3], double hess[9])
{
    aim_flow_bounded_source *bounded = (aim_flow_bounded_source *)user;
    if (!bounded || !bounded->base || !bounded->base->eval) return AIM_ERR_ARG;
    if (!aim_flow_point_in_cell(xyz, bounded->lo, bounded->hi)) {
        aim_flow_bounded_mark_outside(bounded);
        return AIM_ERR_RANGE;
    }
    return bounded->base->eval(bounded->base->user, xyz, deriv_order, scratch, rho, grad, hess);
}

/* A line that failed (status not 0) where the wall stopped it: its last accepted point xyz is at a face of the cell. */
static void aim_flow_note_line_end(const aim_density_source *source, const double xyz[3], int status)
{
    if (status == 0 || !source || source->eval != aim_flow_bounded_source_eval) return;
    aim_flow_bounded_source *bounded = (aim_flow_bounded_source *)source->user;
    for (int32_t d = 0; d < 3; ++d) {
        if (xyz[d] - bounded->lo[d] > 1e-3 && bounded->hi[d] - xyz[d] > 1e-3) continue;
#if defined(_MSC_VER) && !defined(__clang__)
        (void)_InterlockedExchange(&bounded->line_lost, 1L);
#else
        atomic_store_explicit(&bounded->line_lost, 1, memory_order_relaxed);
#endif
        return;
    }
}

/* The kinetic callback of the caller behind the same cell. */
typedef struct aim_flow_bounded_kinetic {
    aim_flow_bounded_source *cell;
    aim_kinetic_eval_fn eval;
    void *user;
} aim_flow_bounded_kinetic;

static int32_t aim_flow_bounded_kinetic_eval(void *user, const double xyz[3], double *scratch, double *G, double *K)
{
    aim_flow_bounded_kinetic *kinetic = (aim_flow_bounded_kinetic *)user;
    if (!kinetic || !kinetic->cell || !kinetic->eval) return AIM_ERR_ARG;
    if (!aim_flow_point_in_cell(xyz, kinetic->cell->lo, kinetic->cell->hi)) {
        aim_flow_bounded_mark_outside(kinetic->cell);
        return AIM_ERR_RANGE;
    }
    return kinetic->eval(kinetic->user, xyz, scratch, G, K);
}

/* A quadrature node of the Becke partition outside the cell of a bounded source. The rule reaches as far as its radial map,
 * whatever the density. Such a node is left out before the source is asked: the population beyond the cell is part of the
 * caller's certified bound, which the entry point adds to the error of every basin. */
static int aim_flow_node_outside_cell(const aim_density_source *source, const double xyz[3])
{
    if (!source || source->eval != aim_flow_bounded_source_eval) return 0;
    const aim_flow_bounded_source *bounded = (const aim_flow_bounded_source *)source->user;
    return !aim_flow_point_in_cell(xyz, bounded->lo, bounded->hi);
}

static int32_t aim_flow_property_count(const aim_flow_state *state)
{
    return (state && state->scalar_bie_enabled) ? AIM_FLOW_PROPERTIES : AIM_FLOW_BASE_PROPERTIES;
}

static int32_t aim_flow_state_dimension(const aim_flow_state *state)
{
    return 4 + aim_flow_property_count(state);
}

typedef struct aim_flow_sample_vec {
    double *xyz;
    double *wts;
    size_t  len;
    size_t  cap;
} aim_flow_sample_vec;

typedef struct aim_flow_stream {
    double value[AIM_FLOW_PROPERTIES];
    double radial_error[AIM_FLOW_PROPERTIES];
    double trajectory_error[AIM_FLOW_PROPERTIES];
    double launch_outward;
    double parameter;
    int32_t status;
    int32_t steps;
    int32_t sink_status;
    int32_t left_through_cutoff;   /* the line ended where the density fell to the cutoff, and not at a minimum or in a closed tube */
    aim_flow_sample_vec samples;
} aim_flow_stream;

typedef struct aim_flow_patch {
    double lo[2];
    double hi[2];
    double value[AIM_FLOW_PROPERTIES];
    double error[2][AIM_FLOW_PROPERTIES];
    double radial_error[AIM_FLOW_PROPERTIES];
    double trajectory_error[AIM_FLOW_PROPERTIES];
    double radial_tolerance;
    int32_t failed;
    uint8_t samples_cached;
    double *sample_xyz;
    double *sample_wts;
    size_t sample_len;
} aim_flow_patch;

/* The stabilizer of an attractor within the operations that take the attractors onto attractors: what its wedge is built from. */
typedef struct aim_flow_site {
    const aim_sym_group *grp;
    const int32_t *stab;      /* indices into grp->ops of the operations that fix the attractor, the identity first */
    int32_t n_stab;
    const double *sing;       /* unit directions from the attractor towards the other attractors that it can share a surface with */
    int32_t n_sing;
    const aim_cp *cps;        /* the critical points of the search: the chart takes its powers from the saddles at its poles */
    int32_t n_cps;
} aim_flow_site;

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
    const aim_flow_sector *sector;   /* the wedge of directions, its images and the chart frame */
    int32_t basin_idx;
    int32_t atom_idx;
    aim_flow_sample_sink_fn sample_sink;
    void *sample_user;
    int32_t collect_samples;
    int32_t fold_samples;      /* 1: a sector sample is pushed once with the weight of its mirror images, which are not pushed */
    int32_t scalar_bie_enabled;
    int64_t deadline_ns;             /* of the field energy (ctx->bie_deadline_ns), 0: none */
    volatile int32_t *deadline_cut;  /* set when a line was not traced because of it */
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
                rc = state->source->eval(state->source->user, xyz, need_order, state->scratch, &r,
                                         need_order >= 1 ? g : NULL, need_order >= 2 ? h : NULL);
                if (state->kinetic_eval(state->kinetic_user, xyz, state->kinetic_scratch, &g_val, &k_val) != AIM_OK) {
                    g_val = NAN;
                    k_val = NAN;
                }
            }
        } else {
            rc = state->source->eval(state->source->user, xyz, need_order, state->scratch, &r,
                                     need_order >= 1 ? g : NULL, need_order >= 2 ? h : NULL);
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
    if ((G || K) && state->kinetic_eval) {
        double g_val = 0.0, k_val = 0.0;
        if (state->kinetic_eval(state->kinetic_user, xyz, state->kinetic_scratch, &g_val, &k_val) == AIM_OK) {
            if (G) *G = g_val;
            if (K) *K = k_val;
        }
    }
}

static double aim_flow_far_distance(const aim_flow_far *far_field, const double xyz[3])
{
    return hypot(hypot(xyz[0] - far_field->origin[0], xyz[1] - far_field->origin[1]), xyz[2] - far_field->origin[2]);
}

static double aim_flow_density(const aim_flow_state *state, const double xyz[3])
{
    if (state->far_field) return 1.0 / aim_flow_far_distance(state->far_field, xyz);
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

int32_t aim_wfn_nearest_point_charge(const aim_wfn *wfn, const double xyz[3])
{
    if (!wfn || !xyz || !wfn->atomic_Z || !wfn->atom_xyz || !aim_all_finite(xyz, 3)) return -1;
    int32_t best = -1;
    double best_distance = INFINITY;
    for (int32_t c = 0; c < wfn->n_atoms; ++c) {
        if (wfn->atomic_Z[c] == 0.0 || aim_wfn_nuclear_zeta(wfn, c) != 0.0) continue;
        const double dx = xyz[0] - wfn->atom_xyz[3u * (size_t)c + 0u];
        const double dy = xyz[1] - wfn->atom_xyz[3u * (size_t)c + 1u];
        const double dz = xyz[2] - wfn->atom_xyz[3u * (size_t)c + 2u];
        const double distance = hypot(hypot(dx, dy), dz);
        if (isfinite(distance) && distance < best_distance) { best_distance = distance; best = c; }
    }
    return best;
}

static void aim_flow_properties(const aim_flow_state *state, const double xyz[3],
                                  double rho, double G, double K, int32_t with_field, double out[AIM_FLOW_PROPERTIES])
{
    out[0] = rho;
    for (int32_t axis = 0; axis < 3; ++axis) out[1 + axis] = -(xyz[axis] - state->origin[axis]) * rho;
    out[4] = G;
    out[5] = K;
    out[6] = 0.0;
    if (state->scalar_bie_enabled && with_field) {
        double value = NAN;
        const int32_t puncture = aim_wfn_nearest_point_charge(state->wfn, xyz);
        if (aim_eval_maxwell_bie_energy_point(
                state->wfn, xyz, puncture, state->maxwell_scratch, &value) == AIM_OK) {
            out[6] = value;
        } else {
            out[6] = NAN;
        }
    }
}

static int aim_flow_far_gradient(const aim_flow_state *state, const double xyz[3], double g[3])
{
    const aim_flow_far *f = state->far_field;
    double ln_rho = NAN;
    return aim_eval_logdensity(state->wfn, f->group, f->lead, f->n_group, NULL, NULL, xyz, f->scratch, &ln_rho, g) &&
           aim_all_finite(g, 3);
}

/* grad and Hessian of ln(rho), the Hessian by central differences of the gradient */
static int aim_flow_far_jet(const aim_flow_state *state, const double xyz[3], double g[3], double hessian[9])
{
    if (!aim_flow_far_gradient(state, xyz, g)) return 0;
    const double step = 1e-5 * fmax(1.0, aim_flow_far_distance(state->far_field, xyz));
    double column[3][3];
    for (int32_t a = 0; a < 3; ++a) {
        double x[3] = {xyz[0], xyz[1], xyz[2]}, plus[3], minus[3];
        x[a] = xyz[a] + step;
        if (!aim_flow_far_gradient(state, x, plus)) return 0;
        x[a] = xyz[a] - step;
        if (!aim_flow_far_gradient(state, x, minus)) return 0;
        for (int32_t k = 0; k < 3; ++k) column[a][k] = (plus[k] - minus[k]) / (2.0 * step);
    }
    for (int32_t a = 0; a < 3; ++a) for (int32_t b = 0; b < 3; ++b) hessian[3 * a + b] = 0.5 * (column[a][b] + column[b][a]);
    return 1;
}

/* The inner flow with its speed multiplied by the distance: v = -r g/(|g| + eps) for g = grad ln(rho), so that a line
 * takes a step for a factor of the distance, and still settles at a minimum of the density where the tails of two
 * centres cancel. Only the field energy is integrated: the density has fallen below the cutoff. */
static int aim_flow_far_rhs(const aim_flow_state *state, const double y[AIM_FLOW_DIM],
                            double derivative[AIM_FLOW_DIM], double *rho_out)
{
    const aim_flow_far *f = state->far_field;
    const double epsilon = 1e-5;
    const double r = aim_flow_far_distance(f, y);
    double g[3], h[9];
    if (!(r > 0.0) || !isfinite(r) || y[3] > 90.0 || !aim_flow_far_jet(state, y, g, h)) return 0;
    const double norm = hypot(hypot(g[0], g[1]), g[2]);
    if (!(norm > 0.0)) return 0;
    const double scale = norm + epsilon;
    double curvature = 0.0, radial = 0.0;
    memset(derivative, 0, AIM_FLOW_DIM * sizeof(double));
    for (int32_t a = 0; a < 3; ++a) {
        derivative[a] = -r * g[a] / scale;
        radial -= g[a] * (y[a] - f->origin[a]) / (r * scale);
        for (int32_t b = 0; b < 3; ++b) curvature += g[a] * h[3 * a + b] * g[b] / (norm * norm);
    }
    /* div v = v.grad(r)/r - r [tr H/scale - |g| (n.H n)/scale^2] */
    derivative[3] = radial - r * ((h[0] + h[4] + h[8]) - norm * curvature / scale) / scale;
    if (y[3] > -70.0) {
        double field = NAN;
        if (aim_eval_maxwell_bie_energy_point(state->wfn, y, aim_wfn_nearest_point_charge(state->wfn, y),
                                              state->maxwell_scratch, &field) != AIM_OK) return 0;
        derivative[4 + 6] = exp(y[3]) * field;
    }
    if (rho_out) *rho_out = 1.0 / r;
    return aim_all_finite(derivative, AIM_FLOW_DIM);
}

/* v = -grad(rho)/(|grad(rho)| + eps rho) follows the reverse gradient
 * trajectories while regularizing their speed. The fourth state is log J. */
static int aim_flow_rhs_with_rho_jac(const void *data, const double y[AIM_FLOW_DIM],
                                     double derivative[AIM_FLOW_DIM], double *rho_out,
                                     double jacobian[AIM_FLOW_DIM][AIM_FLOW_DIM])
{
    const aim_flow_state *state = (const aim_flow_state *)data;
    if (state->far_field) return jacobian ? 0 : aim_flow_far_rhs(state, y, derivative, rho_out);
    double rho = 0.0, gradient[3], hessian[9], laplacian = 0.0, G = 0.0, K = 0.0;
    aim_flow_fields(state, y, &rho, gradient, hessian, &laplacian, &G, &K);
    if (rho_out) *rho_out = rho;
    double norm = hypot(hypot(gradient[0], gradient[1]), gradient[2]);
    if (!(rho > 0.0) || !(norm > 0.0) || !isfinite(rho) || !isfinite(norm) || y[3] > 90.0) return 0;

    const double epsilon = 1e-5;
    const double scale = norm + epsilon * rho;
    if (jacobian) memset(jacobian, 0, AIM_FLOW_DIM * AIM_FLOW_DIM * sizeof(double));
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
    const double tube_jacobian = exp(y[3]);
    double local[AIM_FLOW_PROPERTIES];
    /* The tube of a line that settles at a minimum closes: below exp(-70) the field, most of the cost, adds nothing. */
    aim_flow_properties(state, y, rho, G, K, y[3] > -70.0, local);
    const int32_t n_props = aim_flow_property_count(state);
    for (int32_t i = 0; i < n_props; ++i) derivative[4 + i] = tube_jacobian * local[i];
    if (jacobian) {
        for (int32_t col = 0; col < 3; ++col) {
            double scale_gradient = epsilon * gradient[col];
            for (int32_t row = 0; row < 3; ++row) {
                scale_gradient += gradient[row] * hessian[3 * row + col] / norm;
            }
            for (int32_t row = 0; row < 3; ++row) {
                jacobian[row][col] = -hessian[3 * row + col] / scale +
                                     gradient[row] * scale_gradient / (scale * scale);
            }
        }
        /* The integrated properties depend on the log tube Jacobian through exp(y[3]).
         * The omitted x-derivatives are strictly lower-block couplings; the spatial
         * eigenvalues, which control explicit stability, remain in the exact block above. */
        for (int32_t i = 0; i < n_props; ++i) jacobian[4 + i][3] = derivative[4 + i];
    }
    for (int32_t i = 0; i < aim_flow_state_dimension(state); ++i) if (!isfinite(derivative[i])) return 0;
    return 1;
}

static int aim_flow_rhs_with_rho(const void *data, const double y[AIM_FLOW_DIM],
                                 double derivative[AIM_FLOW_DIM], double *rho_out)
{
    return aim_flow_rhs_with_rho_jac(data, y, derivative, rho_out, NULL);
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

typedef struct aim_flow_oden_ctx {
    const aim_flow_state *state;
} aim_flow_oden_ctx;

static int32_t aim_flow_oden_rhs(void *user, const double *y, double *dy_out, double *rho_out)
{
    const aim_flow_oden_ctx *ctx = (const aim_flow_oden_ctx *)user;
    return aim_flow_rhs_with_rho(ctx->state, y, dy_out, rho_out) ? AIM_OK : AIM_ERR_CONVERGE;
}

/* Tsitouras 5(4), fixed-size workspace via centralized src/aim_ode.c. */
static int aim_flow_tsit5_rho(const aim_flow_state *state, const double y[AIM_FLOW_DIM],
                              const double start_derivative[AIM_FLOW_DIM], double h,
                              double fine[AIM_FLOW_DIM], double coarse[AIM_FLOW_DIM],
                              double end_derivative[AIM_FLOW_DIM],
                              double *end_rho_out, double *delta_rho_weighted_out)
{
    aim_flow_oden_ctx octx = {state};
    return aim_oden_tsit5_step(
        aim_flow_state_dimension(state), aim_flow_oden_rhs, &octx, y, start_derivative, h,
        fine, coarse, end_derivative, end_rho_out, 4, delta_rho_weighted_out) == AIM_OK;
}

static int aim_flow_tsit5(const aim_flow_state *state, const double y[AIM_FLOW_DIM],
                          const double start_derivative[AIM_FLOW_DIM], double h,
                          double fine[AIM_FLOW_DIM], double coarse[AIM_FLOW_DIM],
                          double end_derivative[AIM_FLOW_DIM], double *delta_rho_weighted_out)
{
    return aim_flow_tsit5_rho(state, y, start_derivative, h, fine, coarse, end_derivative,
                              NULL, delta_rho_weighted_out);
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
    int valid = 1;
    for (int32_t i = 0; i < 8; ++i) {
        const int32_t n_sign = i == 7 ? 1 : 2;
        for (int32_t side = 0; side < n_sign; ++side) {
            const double r = midpoint + (side == 0 ? -1.0 : 1.0) * halfwidth * aim_flow_core_node[i];
            double xyz[3], rho = 0.0, G = 0.0, K = 0.0, value[AIM_FLOW_PROPERTIES];
            for (int32_t axis = 0; axis < 3; ++axis) xyz[axis] = center[axis] + r * normal[axis];
            aim_flow_fields(state, xyz, &rho, NULL, NULL, NULL, &G, &K);
            aim_flow_properties(state, xyz, rho, G, K, 1, value);
            if (!aim_all_finite(value, (size_t)aim_flow_property_count(state))) {
                valid = 0;
                break;
            }
            const double radial_measure = halfwidth * r * r;
            for (int32_t k = 0; k < aim_flow_property_count(state); ++k) {
                panel->value[k] += radial_measure * aim_flow_core_kweight[i] * value[k];
                if (gauss_weight[i] > 0.0) gauss[k] += radial_measure * gauss_weight[i] * value[k];
            }
        }
        if (!valid) break;
    }
    if (!valid) {
        for (int32_t k = 0; k < AIM_FLOW_PROPERTIES; ++k) {
            panel->value[k] = NAN;
            panel->error[k] = NAN;
        }
        return;
    }
    for (int32_t k = 0; k < aim_flow_property_count(state); ++k) {
        panel->error[k] = fabs(panel->value[k] - gauss[k]);
    }
}

static void aim_flow_push_trace_step(const aim_flow_state *state, const double y[AIM_FLOW_DIM],
                                       const double d0[AIM_FLOW_DIM], const double y1[AIM_FLOW_DIM],
                                       const double d1[AIM_FLOW_DIM], double h_step, double n_ref,
                                       double tolerance,
                                       aim_flow_stream *stream, aim_flow_sample_vec *sample_vec, int *err_out)
{
    static const double gl3_t[3] = {0.11270166537925831148, 0.5, 0.88729833462074168852};
    static const double gl3_w[3] = {5.0 / 18.0, 8.0 / 18.0, 5.0 / 18.0};
    const double ray_pop_scale = fmax(fabs(y1[4]), fabs(y[4]));
    const double step_err_tol = fmax(8.0 * tolerance, 2e-7) *
                                fmax(fmax(fabs(n_ref), 0.02 * ray_pop_scale), 1e-12);
    double point_xyz[3 * AIM_FLOW_DENSE_MAX_SEGMENTS][3];
    double point_weight[3 * AIM_FLOW_DENSE_MAX_SEGMENTS];
    const size_t base_len = sample_vec->len;
    double prev_integral = 0.0;
    for (int32_t level = 0; level <= 7; ++level) {
        const int32_t nseg = 1 << level;
        double integral = 0.0;
        size_t npoint = 0;
        int valid = 1;
        for (int32_t seg = 0; seg < nseg && valid; ++seg) {
            for (int32_t k = 0; k < 3; ++k) {
                const double t = ((double)seg + gl3_t[k]) / (double)nseg;
                const double u = 1.0 - t;
                const double h00 = u * u * (1.0 + 2.0 * t);
                const double h10 = t * u * u;
                const double h01 = t * t * (1.0 + 2.0 * u);
                const double h11 = -t * t * u;
                for (int32_t d = 0; d < 3; ++d) {
                    point_xyz[npoint][d] = h00 * y[d] + h10 * h_step * d0[d] +
                                           h01 * y1[d] + h11 * h_step * d1[d];
                }
                const double lj = h00 * y[3] + h10 * h_step * d0[3] + h01 * y1[3] + h11 * h_step * d1[3];
                if (!isfinite(lj) || lj > 90.0) { valid = 0; break; }
                point_weight[npoint] = (h_step / (double)nseg) * gl3_w[k] * exp(lj);
                const double rho_k = aim_flow_density(state, point_xyz[npoint]);
                if (!isfinite(rho_k)) { valid = 0; break; }
                integral += point_weight[npoint] * rho_k;
                ++npoint;
            }
        }
        if (valid) {
            const double mismatch = fabs(integral - n_ref);
            if (mismatch <= step_err_tol) {
                for (size_t k = 0; k < npoint; ++k) {
                    if (!aim_flow_sample_push(sample_vec, point_xyz[k], point_weight[k])) {
                        sample_vec->len = base_len;
                        stream->sink_status = AIM_ERR_NOMEM;
                        *err_out = 10;
                        return;
                    }
                }
                *err_out = 0;
                return;
            }
            /* If GL3 along the fixed Hermite interpolant has already converged away from n_ref,
             * higher GL3 subdivision will not close the Hermite-vs-Tsit5 discrepancy; halve h. */
            if (level >= 1 && fabs(integral - prev_integral) <= 0.2 * mismatch) {
                break;
            }
            prev_integral = integral;
        }
    }
    sample_vec->len = base_len;
    *err_out = 11; /* Dense-output quadrature needs a smaller accepted ODE step. */
}

/* Generic density sources expose at most Hessians, so the Rodas W-Jacobian
 * cannot contain the third-derivative couplings into log(J) and the auxiliary
 * integrals. Check the active increments independently along the accepted
 * Hermite dense path. Successive composite GL3 rules must agree within one
 * quarter of the controller's local component scale, as must the refined rule
 * and Rodas increment; this budgets at most half a local ODE tolerance for the
 * two checks together. The population comparison retains the existing
 * stricter relative test used by sampled Tsit5 steps. If sampling is requested,
 * the accepted GL3 nodes themselves become the samples; rejected trials append
 * nothing, so their weights can never leak into the next step. */
static void aim_flow_rodas_source_auxiliary_check(
    const aim_flow_state *state, const double y[AIM_FLOW_DIM], const double d0[AIM_FLOW_DIM],
    const double y1[AIM_FLOW_DIM], const double d1[AIM_FLOW_DIM], double h_step,
    double delta_rho_weighted, double tolerance, aim_flow_stream *stream,
    aim_flow_sample_vec *sample_vec, int *err_out)
{
    static const double gl3_t[3] = {0.11270166537925831148, 0.5, 0.88729833462074168852};
    static const double gl3_w[3] = {5.0 / 18.0, 8.0 / 18.0, 5.0 / 18.0};
    double point_xyz[3 * AIM_FLOW_DENSE_MAX_SEGMENTS][3];
    double point_weight[3 * AIM_FLOW_DENSE_MAX_SEGMENTS];
    double previous[AIM_FLOW_PROPERTIES] = {0.0};
    const size_t base_len = sample_vec ? sample_vec->len : 0u;
    const double quad_fraction = fmax(0.25 * tolerance, 1e-8);
    const double population_tolerance = quad_fraction * fmax(fabs(delta_rho_weighted), 1e-12);

    if (!err_out) return;
    *err_out = 11;
    if (!state || !state->source || !y || !d0 || !y1 || !d1 || !stream || !err_out ||
        !(h_step > 0.0) || !isfinite(h_step) || !(tolerance > 0.0) || !isfinite(tolerance) ||
        !isfinite(delta_rho_weighted)) {
        if (stream) stream->sink_status = AIM_ERR_ARG;
        return;
    }
    const double state_pop_inc = y1[4] - y[4];
    const double pop_state_scale = 1.0 + fmax(fabs(state_pop_inc), fabs(delta_rho_weighted));
    if (!isfinite(state_pop_inc) ||
        fabs(state_pop_inc - delta_rho_weighted) > quad_fraction * pop_state_scale) {
        return;
    }
    for (int32_t level = 0; level <= 7; ++level) {
        const int32_t nseg = 1 << level;
        double integral[AIM_FLOW_PROPERTIES] = {0.0};
        size_t npoint = 0u;
        int valid = 1;
        for (int32_t seg = 0; seg < nseg && valid; ++seg) {
            for (int32_t k = 0; k < 3; ++k) {
                const double t = ((double)seg + gl3_t[k]) / (double)nseg;
                const double u = 1.0 - t;
                const double h00 = u * u * (1.0 + 2.0 * t);
                const double h10 = t * u * u;
                const double h01 = t * t * (1.0 + 2.0 * u);
                const double h11 = -t * t * u;
                for (int32_t d = 0; d < 3; ++d) {
                    point_xyz[npoint][d] = h00 * y[d] + h10 * h_step * d0[d] +
                                           h01 * y1[d] + h11 * h_step * d1[d];
                }
                const double log_jacobian = h00 * y[3] + h10 * h_step * d0[3] +
                                            h01 * y1[3] + h11 * h_step * d1[3];
                if (!isfinite(log_jacobian) || log_jacobian > 90.0) {
                    valid = 0;
                    break;
                }
                double rho = NAN, G = 0.0, K = 0.0;
                aim_flow_fields(state, point_xyz[npoint], &rho, NULL, NULL, NULL, &G, &K);
                if (!(rho > 0.0) || !isfinite(rho) || !isfinite(G) || !isfinite(K)) {
                    valid = 0;
                    break;
                }
                double property[AIM_FLOW_PROPERTIES];
                aim_flow_properties(state, point_xyz[npoint], rho, G, K, 1, property);
                point_weight[npoint] = (h_step / (double)nseg) * gl3_w[k] * exp(log_jacobian);
                if (!isfinite(point_weight[npoint])) {
                    valid = 0;
                    break;
                }
                for (int32_t j = 0; j < aim_flow_property_count(state); ++j) {
                    integral[j] += point_weight[npoint] * property[j];
                }
                ++npoint;
            }
        }
        for (int32_t j = 0; j < aim_flow_property_count(state) && valid; ++j) {
            if (!isfinite(integral[j])) valid = 0;
        }
        if (valid) {
            int converged = level > 0;
            if (converged) {
                const double state_population_increment = y1[4] - y[4];
                const double population_state_scale = 1.0 +
                    fmax(fabs(state_population_increment), fabs(delta_rho_weighted));
                if (fabs(integral[0] - previous[0]) > population_tolerance ||
                    fabs(integral[0] - delta_rho_weighted) > population_tolerance ||
                    !isfinite(state_population_increment) ||
                    fabs(state_population_increment - delta_rho_weighted) > quad_fraction * population_state_scale) {
                    converged = 0;
                }
                for (int32_t j = 1; j < aim_flow_property_count(state) && converged; ++j) {
                    const double increment = y1[4 + j] - y[4 + j];
                    const double scale = 1.0 + fmax(fabs(y[4 + j]), fabs(y1[4 + j]));
                    const double allowed = quad_fraction * scale;
                    if (!isfinite(increment) || !isfinite(scale) ||
                        fabs(integral[j] - previous[j]) > allowed ||
                        fabs(integral[j] - increment) > allowed) {
                        converged = 0;
                    }
                }
            }
            if (converged) {
                if (sample_vec) {
                    for (size_t p = 0; p < npoint; ++p) {
                        if (!aim_flow_sample_push(sample_vec, point_xyz[p], point_weight[p])) {
                            sample_vec->len = base_len;
                            stream->sink_status = AIM_ERR_NOMEM;
                            *err_out = 10;
                            return;
                        }
                    }
                }
                *err_out = 0;
                return;
            }
            if (level >= 1) {
                const double pop_diff = fabs(integral[0] - previous[0]);
                const double pop_mis = fabs(integral[0] - delta_rho_weighted);
                if (pop_diff <= 0.2 * pop_mis && pop_mis > population_tolerance) {
                    break;
                }
            }
            memcpy(previous, integral, sizeof(previous));
        }
    }
    if (sample_vec) sample_vec->len = base_len;
}

#ifndef AIM_HOSTED_TU
/* Hidden seam for the manufactured unit regression below. It exercises the
 * same generic-source validator as the stiff fallback without exposing a
 * public API or adding a runtime test mode to the integrator. */
AIM_INTERNAL int32_t aim_flow_test_rodas_source_auxiliary_check(
    const aim_density_source *source, const double origin[3], const double y[AIM_FLOW_DIM],
    const double d0[AIM_FLOW_DIM], const double y1[AIM_FLOW_DIM], const double d1[AIM_FLOW_DIM],
    double h_step, double delta_rho_weighted, double tolerance,
    double sample_xyz_out[3 * AIM_FLOW_DENSE_MAX_SAMPLES],
    double sample_wts_out[AIM_FLOW_DENSE_MAX_SAMPLES], size_t sample_capacity, size_t *sample_count_out)
{
    if (!source || !source->eval || !origin || !y || !d0 || !y1 || !d1 ||
        !sample_xyz_out || !sample_wts_out || !sample_count_out || source->n_scratch < 0 ||
        (uint64_t)source->n_scratch > SIZE_MAX / sizeof(double) ||
        sample_capacity > (size_t)AIM_FLOW_DENSE_MAX_SAMPLES) return AIM_ERR_ARG;
    *sample_count_out = 0u;
    aim_flow_state state = {0};
    state.source = source;
    state.origin = origin;
    state.scratch = (double *)calloc((size_t)(source->n_scratch > 0 ? source->n_scratch : 1), sizeof(double));
    if (!state.scratch) return AIM_ERR_NOMEM;
    aim_flow_stream stream = {0};
    aim_flow_sample_vec samples = {0};
    const double sentinel_xyz[3] = {9.0, 8.0, 7.0};
    int err = 0;
    int32_t rc = AIM_ERR_NOMEM;
    if (!aim_flow_sample_push(&samples, sentinel_xyz, 11.0)) goto done;
    aim_flow_rodas_source_auxiliary_check(&state, y, d0, y1, d1, h_step, delta_rho_weighted,
                                           tolerance, &stream, &samples, &err);
    if (err == 0) rc = AIM_OK;
    else if (err == 11) rc = AIM_ERR_CONVERGE;
    else if (err == 10) rc = AIM_ERR_NOMEM;
    if (samples.len > sample_capacity) {
        rc = AIM_ERR_RANGE;
        goto done;
    }
    for (size_t p = 0; p < samples.len; ++p) {
        memcpy(sample_xyz_out + 3u * p, samples.xyz + 3u * p, 3u * sizeof(double));
        sample_wts_out[p] = samples.wts[p];
    }
    *sample_count_out = samples.len;
done:
    free(samples.xyz);
    free(samples.wts);
    free(state.scratch);
    return rc;
}
#endif /* !AIM_HOSTED_TU */

static int aim_flow_halve_step(double *h)
{
    if (!h || !isfinite(*h) || !(*h > 0.0)) return 0;
    *h *= 0.5;
    return isfinite(*h) && *h > 1e-9;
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
            for (int32_t k = 0; k < aim_flow_property_count(state); ++k) {
                total[k] += panel[i].value[k];
                error[k] += panel[i].error[k];
            }
        }
        if (!aim_all_finite(total, (size_t)aim_flow_property_count(state)) ||
            !aim_all_finite(error, (size_t)aim_flow_property_count(state))) return 9;
        double max_scaled_error = 0.0;
        for (int32_t k = 0; k < aim_flow_property_count(state); ++k) {
            const double scale = (k == 0 || (k == 6 && state->scalar_bie_enabled))
                ? 1.0 : fmax(1.0, fabs(total[k]));
            max_scaled_error = fmax(max_scaled_error, error[k] / scale);
        }
        if (max_scaled_error <= tolerance) break;
        if (n_panel >= (size_t)max_panels) return 9;
        size_t worst = 0;
        double worst_score = -1.0;
        for (size_t i = 0; i < n_panel; ++i) {
            double score = 0.0;
            for (int32_t k = 0; k < aim_flow_property_count(state); ++k) {
                const double scale = (k == 0 || (k == 6 && state->scalar_bie_enabled))
                    ? 1.0 : fmax(1.0, fabs(total[k]));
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
            for (int32_t k = 0; k < aim_flow_property_count(state); ++k) {
                const double scale = (k == 0 || (k == 6 && state->scalar_bie_enabled))
                    ? 1.0 : fmax(1.0, fabs(total[k]));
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
    for (int32_t k = 0; k < aim_flow_property_count(state); ++k) {
        stream->value[k] += total[k];
        stream->radial_error[k] = error[k];
    }
    return 0;
}

static int aim_flow_outward_speed(const aim_flow_state *state, const double xyz[3],
                                  const double normal[3], double *outward, double *rho_out)
{
    double rho = NAN, gradient[3];
    aim_flow_fields(state, xyz, &rho, gradient, NULL, NULL, NULL, NULL);
    const double norm = hypot(hypot(gradient[0], gradient[1]), gradient[2]);
    const double scale = norm + 1e-5 * rho;
    if (!(rho > 0.0) || !(norm > 0.0) || !(scale > 0.0) || !isfinite(rho) || !isfinite(norm) ||
        !isfinite(scale)) return 0;
    *outward = -(gradient[0] * normal[0] + gradient[1] * normal[1] + gradient[2] * normal[2]) / scale;
    if (rho_out) *rho_out = rho;
    return isfinite(*outward);
}

/* Exact Jacobian block for v = -grad(rho)/(|grad(rho)| + eps rho). The
 * auxiliary flow variables are downstream integrals; their omitted x-block
 * derivatives do not change the eigenvalues that limit explicit stability. */
static int aim_flow_spatial_jacobian(const aim_flow_state *state, const double y[AIM_FLOW_DIM],
                                     const double derivative[AIM_FLOW_DIM],
                                     double jacobian[AIM_FLOW_DIM * AIM_FLOW_DIM], double *norm_out)
{
    if (state->far_field) return 0; /* the far lines spread and are not stiff */
    double rho = NAN, gradient[3], hessian[9];
    aim_flow_fields(state, y, &rho, gradient, hessian, NULL, NULL, NULL);
    const double norm = hypot(hypot(gradient[0], gradient[1]), gradient[2]);
    const double epsilon = 1e-5;
    const double scale = norm + epsilon * rho;
    if (!(rho > 0.0) || !(norm > 0.0) || !(scale > 0.0) || !isfinite(rho) ||
        !isfinite(norm) || !isfinite(scale) || y[3] > 90.0) return 0;
    const int32_t dimension = aim_flow_state_dimension(state);
    memset(jacobian, 0, (size_t)dimension * (size_t)dimension * sizeof(double));
    for (int32_t col = 0; col < 3; ++col) {
        double scale_gradient = epsilon * gradient[col];
        for (int32_t row = 0; row < 3; ++row) {
            scale_gradient += gradient[row] * hessian[3 * row + col] / norm;
        }
        for (int32_t row = 0; row < 3; ++row) {
            jacobian[(size_t)row * (size_t)dimension + (size_t)col] =
                -hessian[3 * row + col] / scale + gradient[row] * scale_gradient / (scale * scale);
            if (!isfinite(jacobian[(size_t)row * (size_t)dimension + (size_t)col])) return 0;
        }
    }
    for (int32_t i = 0; i < aim_flow_property_count(state); ++i) {
        jacobian[(size_t)(4 + i) * (size_t)dimension + 3u] = derivative[4 + i];
    }
    double norm_inf = 0.0;
    for (int32_t row = 0; row < 3; ++row) {
        double row_sum = 0.0;
        for (int32_t col = 0; col < 3; ++col) {
            row_sum += fabs(jacobian[(size_t)row * (size_t)dimension + (size_t)col]);
        }
        norm_inf = fmax(norm_inf, row_sum);
    }
    if (norm_out) *norm_out = norm_inf;
    return isfinite(norm_inf);
}

/* Rodas5P, 5(4), delegating tableau and active-size factorization to src/aim_ode.c. */
static int aim_flow_rodas5p_step(const aim_flow_state *state, const double y[AIM_FLOW_DIM],
                                const double start_derivative[AIM_FLOW_DIM],
                                double jacobian[AIM_FLOW_DIM * AIM_FLOW_DIM], double h,
                                double fine[AIM_FLOW_DIM], double coarse[AIM_FLOW_DIM],
                                double end_derivative[AIM_FLOW_DIM], double *end_rho_out,
                                double *delta_rho_weighted_out)
{
    aim_flow_oden_ctx octx = {state};
    return aim_oden_rodas5p_step(
        aim_flow_state_dimension(state), aim_flow_oden_rhs, &octx, y, start_derivative, jacobian, h,
        fine, coarse, end_derivative, end_rho_out, 4, delta_rho_weighted_out) == AIM_OK;
}

/* A stream that has come to rest above the density cutoff ends where it stands when the density has a nondegenerate local
 * minimum there (a cage critical point, signature +3) and the tube of its neighbours has closed. The descent flow converges
 * to such a minimum from a whole neighbourhood, so a positive measure of the lines of a basin ends there (the inside of
 * the cage of tetrahedrane: rho = 0.19 at its centre, Hessian eigenvalues 0.1985 three times), and once the regularization
 * of the speed, |g| + eps rho, takes over the tube closes at the rate tr(H) / (eps rho): the lines of tetrahedrane have
 * log J (y[3]) = -64 to -76 when their speed falls below 1e-6. With y[3] <= aim_flow_settled_log_j what is left of the tube
 * integral is bounded by rho exp(y[3]) eps rho / tr(H), which must be below 1e-3 of the tolerance of the line (a shallow
 * minimum, with a small tr(H), fails that test and stays unresolved). The minimum is read on the
 * Hessian: every pivot of its LDL^T factorization above aim_flow_minimum_pivot of its trace. A saddle, a point with a flat
 * direction and a point whose tube is still open are not settled, and their lines stay unresolved. */
static const double aim_flow_settled_log_j = -30.0;
static const double aim_flow_minimum_pivot = 1e-3;
static const double aim_flow_ring_zero = 1e-6;       /* of the trace: the eigenvalue along a ring of minima */

static int aim_flow_settled_at_minimum(const aim_flow_state *state, const double y[AIM_FLOW_DIM], double tolerance)
{
    double rho = NAN, gradient[3] = {NAN, NAN, NAN}, h[9];
    if (state->far_field) {
        /* in units of the density there; the field energy still open is bounded as the density is inside the cutoff */
        if (!aim_flow_far_jet(state, y, gradient, h)) return 0;
        rho = 1.0;
    } else {
        aim_flow_fields(state, y, &rho, gradient, h, NULL, NULL, NULL);
    }
    if (!(rho > 0.0) || !isfinite(rho) || !aim_all_finite(h, 9)) return 0;
    const double trace = h[0] + h[4] + h[8];
    if (!(trace > 0.0)) return 0;
    /* The relative test below does not bound a shallow minimum: the part of the tube integral still open,
     * rho exp(log J) eps rho / tr(H) with the eps of the speed regularization, must itself be far below the tolerance. */
    if (!(rho * exp(y[3]) * 1e-5 * rho / trace <= 1e-3 * tolerance)) return 0;
    /* A molecule with an axis has rings of minima: two eigenvalues of the Hessian are positive and the third, along the
     * ring, is zero. The lines of a neighbourhood of the ring end on it, as those of a cage end at its point, and the
     * bound above covers what is left of the tube. The zero is read on the invariants: det H / e2 is the small
     * eigenvalue when the other two are not small. */
    const double e2 = h[0] * h[4] - h[1] * h[3] + h[0] * h[8] - h[2] * h[6] + h[4] * h[8] - h[5] * h[7];
    const double det = h[0] * (h[4] * h[8] - h[5] * h[7]) - h[1] * (h[3] * h[8] - h[5] * h[6]) +
                       h[2] * (h[3] * h[7] - h[4] * h[6]);
    if (e2 > aim_flow_minimum_pivot * trace * trace && fabs(det) <= aim_flow_ring_zero * trace * e2) return 1;
    const double pivot_floor = aim_flow_minimum_pivot * trace;
    const double d0 = h[0];
    if (!(d0 > pivot_floor)) return 0;
    const double l10 = h[3] / d0, l20 = h[6] / d0;
    const double d1 = h[4] - l10 * l10 * d0;
    if (!(d1 > pivot_floor)) return 0;
    const double l21 = (h[7] - l20 * l10 * d0) / d1;
    const double d2 = h[8] - l20 * l20 * d0 - l21 * l21 * d1;
    return d2 > pivot_floor;
}

static int aim_flow_trace(const aim_flow_state *state, double y[AIM_FLOW_DIM], double cutoff,
                            double tolerance, aim_flow_stream *stream, aim_flow_sample_vec *sample_vec)
{
    double h = 0.02;
    double rho = NAN;
    double start_derivative[AIM_FLOW_DIM];
    if (!aim_flow_rhs_with_rho(state, y, start_derivative, &rho)) return !(rho > cutoff) || !isfinite(rho) ? 3 : 4;
    if (!(rho > cutoff) || !isfinite(rho)) return 3;
    int32_t stalls = 0, explicit_rejections = 0, rodas_steps_left = 0, dense_hold_steps = 0;
    for (int32_t attempt = 0; attempt < 12000 && stream->parameter < 1000.0; ++attempt) {
        if (y[3] <= -200.0 && start_derivative[3] <= 0.0) {
            for (int32_t i = 0; i < aim_flow_property_count(state); ++i) stream->value[i] += y[4 + i];
            return 0;
        }
        const double flow_speed = hypot(hypot(start_derivative[0], start_derivative[1]), start_derivative[2]);
        if (stream->parameter > 0.5 && flow_speed < 1e-6) {
            /* A trajectory that settles above cutoff at a non-attractor stationary set does not cover the exterior.
             * Mark it unresolved so the default wrapper can use its compatibility ray path. A trajectory that settles at
             * a minimum of the density with its tube closed has covered all of its line, and ends. */
            if (y[3] <= aim_flow_settled_log_j && aim_flow_settled_at_minimum(state, y, tolerance)) {
                for (int32_t i = 0; i < aim_flow_property_count(state); ++i) stream->value[i] += y[4 + i];
                return 0;
            }
            return 8;
        }
        double fine[AIM_FLOW_DIM] = {0.0}, coarse[AIM_FLOW_DIM] = {0.0};
        double end_derivative[AIM_FLOW_DIM] = {0.0};
        double end_rho = rho;
        double delta_rho_weighted = 0.0;
        double jacobian[AIM_FLOW_DIM * AIM_FLOW_DIM];
        double error = INFINITY;
        int used_rodas = rodas_steps_left > 0;
        if (used_rodas) {
            double jacobian_norm = 0.0;
            if (!aim_flow_spatial_jacobian(state, y, start_derivative, jacobian, &jacobian_norm) ||
                !aim_flow_rodas5p_step(state, y, start_derivative, jacobian, h, fine, coarse,
                                       end_derivative, &end_rho, &delta_rho_weighted)) {
                rodas_steps_left = 0;
                explicit_rejections = 0;
                if (!aim_flow_halve_step(&h)) return 4;
                continue;
            }
        } else if (!aim_flow_tsit5_rho(state, y, start_derivative, h, fine, coarse,
                                       end_derivative, &end_rho, &delta_rho_weighted)) {
            /* Invalid density/RHS stages are not stiffness evidence. */
            explicit_rejections = 0;
            if (!aim_flow_halve_step(&h)) return 4;
            continue;
        }

        error = 0.0;
        for (int32_t i = 0; i < aim_flow_state_dimension(state); ++i) {
            const double scale = tolerance * (1.0 + fmax(fabs(y[i]), fabs(fine[i])));
            error = fmax(error, fabs(coarse[i] - fine[i]) / scale);
        }
        if (!isfinite(error)) error = INFINITY;
        if (!used_rodas && error > 1.0) {
            ++explicit_rejections;
            /* Switch only after repeated valid explicit rejections and only when
             * h*||J_x|| says the spatial flow is near an explicit stability limit. */
            if (explicit_rejections >= 4) {
                double jacobian_norm = 0.0;
                if (aim_flow_spatial_jacobian(state, y, start_derivative, jacobian, &jacobian_norm) &&
                    h * jacobian_norm >= 3.0) {
                    rodas_steps_left = 3;
                    used_rodas = 1;
                    if (!aim_flow_rodas5p_step(state, y, start_derivative, jacobian, h, fine, coarse,
                                               end_derivative, &end_rho, &delta_rho_weighted)) {
                        rodas_steps_left = 0;
                        if (!aim_flow_halve_step(&h)) return 4;
                        continue;
                    }
                    error = 0.0;
                    for (int32_t i = 0; i < aim_flow_state_dimension(state); ++i) {
                        const double scale = tolerance * (1.0 + fmax(fabs(y[i]), fabs(fine[i])));
                        error = fmax(error, fabs(coarse[i] - fine[i]) / scale);
                    }
                    if (!isfinite(error)) error = INFINITY;
                }
            }
        }

        const double end = (error <= 1.0) ? end_rho : rho;
        if (error <= 1.0 && !state->far_field && end > rho * (1.0 + 1e-12)) {
            if (!aim_flow_halve_step(&h)) return 4;
            if (!used_rodas) explicit_rejections = 0;
            if (++stalls > 30) return 5;
            continue;
        }
        if (error <= 1.0) {
            if (end <= cutoff && used_rodas) {
                /* Localize the cutoff event with the same Rodas5P method and
                 * unchanged accepted start state. */
                const double end_tol = fmax(1e-7, fmin(2e-3, 100.0 * tolerance));
                double lo = 0.0, hi = h, tmp_rho = rho;
                double tmp_fine[AIM_FLOW_DIM], tmp_coarse[AIM_FLOW_DIM], tmp_derivative[AIM_FLOW_DIM];
                for (int32_t it = 0; it < 64 && hi - lo > end_tol; ++it) {
                    const double mid = 0.5 * (lo + hi);
                    if (!aim_flow_rodas5p_step(state, y, start_derivative, jacobian, mid,
                                               tmp_fine, tmp_coarse, tmp_derivative, &tmp_rho, NULL)) {
                        hi = mid;
                    } else if (tmp_rho > cutoff) lo = mid;
                    else hi = mid;
                }
                const double h_end = 0.5 * (lo + hi);
                if (!aim_flow_rodas5p_step(state, y, start_derivative, jacobian, h_end,
                                           fine, coarse, end_derivative, &end_rho,
                                           &delta_rho_weighted)) {
                    if (!aim_flow_halve_step(&h)) return 4;
                    continue;
                }
                error = 0.0;
                for (int32_t i = 0; i < aim_flow_state_dimension(state); ++i) {
                    const double scale = tolerance * (1.0 + fmax(fabs(y[i]), fabs(fine[i])));
                    error = fmax(error, fabs(coarse[i] - fine[i]) / scale);
                }
                if (error > 1.0) {
                    if (!aim_flow_halve_step(&h)) return 4;
                    continue;
                }
                if (used_rodas && state->source) {
                    int push_rc = 0;
                    aim_flow_rodas_source_auxiliary_check(state, y, start_derivative, fine, end_derivative,
                                                            h_end, delta_rho_weighted, tolerance,
                                                            stream, sample_vec, &push_rc);
                    if (push_rc == 11) {
                        dense_hold_steps = 2;
                        if (!aim_flow_halve_step(&h)) return 4;
                        continue;
                    }
                    if (push_rc != 0) return push_rc;
                } else if (sample_vec) {
                    int push_rc = 0;
                    aim_flow_push_trace_step(state, y, start_derivative, fine, end_derivative,
                                             h_end, delta_rho_weighted, tolerance,
                                             stream, sample_vec, &push_rc);
                    if (push_rc == 11) {
                        dense_hold_steps = 2;
                        if (!aim_flow_halve_step(&h)) return 4;
                        continue;
                    }
                    if (push_rc != 0) return push_rc;
                }
                for (int32_t i = 0; i < aim_flow_property_count(state); ++i) {
                    stream->value[i] += fine[4 + i];
                    if (state->scalar_bie_enabled) {
                        stream->trajectory_error[i] += fabs(fine[4 + i] - coarse[4 + i]);
                    }
                }
                stream->parameter += h_end;
                ++stream->steps;
                memcpy(y, fine, sizeof(fine));
                stream->left_through_cutoff = 1;
                return 0;
            }
            if (end <= cutoff) {
                const double end_tol = fmax(1e-7, fmin(2e-3, 100.0 * tolerance));
                double lo = 0.0, hi = h;
                for (int32_t it = 0; it < 64 && hi - lo > end_tol; ++it) {
                    const double mid = 0.5 * (lo + hi);
                    if (!aim_flow_tsit5(state, y, start_derivative, mid, fine, NULL, NULL, NULL)) return 6;
                    if (aim_flow_density(state, fine) > cutoff) lo = mid;
                    else hi = mid;
                }
                const double h_end = 0.5 * (lo + hi);
                if (!aim_flow_tsit5(state, y, start_derivative, h_end, fine, coarse, end_derivative,
                                    &delta_rho_weighted)) return 6;
                error = 0.0;
                for (int32_t i = 0; i < aim_flow_state_dimension(state); ++i) {
                    const double scale = tolerance * (1.0 + fmax(fabs(y[i]), fabs(fine[i])));
                    error = fmax(error, fabs(coarse[i] - fine[i]) / scale);
                }
                if (!isfinite(error) || error > 1.0) {
                    if (!aim_flow_halve_step(&h)) return 4;
                    continue;
                }
                if (sample_vec) {
                    int push_rc = 0;
                    aim_flow_push_trace_step(state, y, start_derivative, fine, end_derivative,
                                             h_end, delta_rho_weighted, tolerance,
                                             stream, sample_vec, &push_rc);
                    if (push_rc == 11) {
                        dense_hold_steps = 2;
                        if (!aim_flow_halve_step(&h)) return 4;
                        continue;
                    }
                    if (push_rc != 0) return push_rc;
                }
                for (int32_t i = 0; i < aim_flow_property_count(state); ++i) {
                    stream->value[i] += fine[4 + i];
                    if (state->scalar_bie_enabled) {
                        stream->trajectory_error[i] += fabs(fine[4 + i] - coarse[4 + i]);
                    }
                }
                stream->parameter += h_end;
                ++stream->steps;
                memcpy(y, fine, sizeof(fine));
                stream->left_through_cutoff = 1;
                return 0;
            }
            if (used_rodas && state->source) {
                int push_rc = 0;
                aim_flow_rodas_source_auxiliary_check(state, y, start_derivative, fine, end_derivative,
                                                        h, delta_rho_weighted, tolerance,
                                                        stream, sample_vec, &push_rc);
                if (push_rc == 11) {
                    dense_hold_steps = 2;
                    if (!aim_flow_halve_step(&h)) return 4;
                    continue;
                }
                if (push_rc != 0) return push_rc;
            } else if (sample_vec) {
                int push_rc = 0;
                aim_flow_push_trace_step(state, y, start_derivative, fine, end_derivative,
                                         h, delta_rho_weighted, tolerance,
                                         stream, sample_vec, &push_rc);
                if (push_rc == 11) {
                    dense_hold_steps = 2;
                    if (!aim_flow_halve_step(&h)) return 4;
                    continue;
                }
                if (push_rc != 0) return push_rc;
            }
            if (!state->far_field && end >= rho && ++stalls > 30) return 5; /* a far line may turn inwards to a minimum */
            if (end < rho) stalls = 0;
            if (state->scalar_bie_enabled) {
                for (int32_t i = 0; i < aim_flow_property_count(state); ++i) {
                    stream->trajectory_error[i] += fabs(fine[4 + i] - coarse[4 + i]);
                }
            }
            rho = end;
            stream->parameter += h;
            ++stream->steps;
            memcpy(y, fine, sizeof(fine));
            memcpy(start_derivative, end_derivative, sizeof(start_derivative));
            explicit_rejections = 0;
            if (used_rodas && rodas_steps_left > 0) --rodas_steps_left;
        }
        const double exponent = -0.2;
        double factor = error > 0.0 ? 0.88 * pow(error, exponent) : 2.0;
        if (error <= 1.0 && dense_hold_steps > 0) {
            factor = fmin(factor, 1.0);
            --dense_hold_steps;
        }
        const double h_cap = (stream->parameter < 2.0) ? 0.30 : fmin(1.50, 0.30 + 0.25 * (stream->parameter - 2.0));
        h = fmin(h_cap, h * fmax(0.20, fmin(error > 1.0 ? 0.75 : 2.0, factor)));
        if (!(h > 1e-9)) return 4;
    }
    return 7;
}

/* The distance where the traced exterior ends: the directions of the lines change by about d/r beyond r, d a bond length, so
 * that what the closing cones misplace between two basins is of order sum Z^2 d/(2 r^2), 1e-4 hartree and less. */
static const double aim_flow_far_end = 1000.0;

/* The field energy of one line outside the density cutoff. Its density falls as r^-4, not as the electron density: outside
 * the surface where the line left there is a part of order sum Z^2/(2 r), and the surfaces between the basins still turn
 * there. The line is followed along the same flow with the direction taken from ln(rho) to aim_flow_far_end, and the rest
 * is the integral over the cone from the centre of the nuclear charge through the end of its tube, with u = R/r:
 *     J (v.e)/|v|^2 R int_0^1 f(R e/u) u^-4 du.
 * On return y is the end of the line. Returns 0 or a stream status. */
static int aim_flow_integrate_exterior(const aim_flow_state *inner, const aim_flow_far *far_field, double y[AIM_FLOW_DIM],
                                       double step_tolerance, double tolerance, aim_flow_stream *stream)
{
    static const double gauss_weight[8] = {
        0.0, 0.12948496616886969327, 0.0, 0.27970539148927666790,
        0.0, 0.38183005050511894495, 0.0, 0.41795918367346938776
    };
    double derivative[AIM_FLOW_DIM];
    if (!aim_flow_rhs_with_rho(inner, y, derivative, NULL)) return 10;
    const double speed = hypot(hypot(derivative[0], derivative[1]), derivative[2]);
    aim_flow_state state = *inner;
    state.far_field = far_field;
    double R = aim_flow_far_distance(far_field, y);
    if (!(speed > 0.0) || !(R > 0.0)) return 10;
    y[3] += log(R / speed); /* the same tube, traversed with the speed r */
    for (int32_t k = 4; k < AIM_FLOW_DIM; ++k) y[k] = 0.0;
    if (R < aim_flow_far_end) {
        const double parameter = stream->parameter;
        stream->parameter = 0.0;
        stream->left_through_cutoff = 0;
        const int status = aim_flow_trace(&state, y, 1.0 / aim_flow_far_end, step_tolerance, stream, NULL);
        stream->parameter += parameter;
        if (status) return status;
        if (!stream->left_through_cutoff) return 0; /* the line ended at a minimum of the density */
        R = aim_flow_far_distance(far_field, y);
    }
    if (!aim_flow_rhs_with_rho(&state, y, derivative, NULL)) return 10;
    double e[3], outward = 0.0, speed_squared = 0.0;
    for (int32_t k = 0; k < 3; ++k) {
        e[k] = (y[k] - far_field->origin[k]) / R;
        outward += derivative[k] * e[k];
        speed_squared += derivative[k] * derivative[k];
    }
    if (!(outward > 0.0)) return 10;
    outward /= speed_squared; /* J = A |v|: the area of the tube seen from the origin is A (v.e)/|v| = J (v.e)/|v|^2 */
    double kronrod = 0.0, gauss = 0.0;
    for (int32_t i = 0; i < 8; ++i) {
        for (int32_t side = 0; side < (i == 7 ? 1 : 2); ++side) {
            const double u = 0.5 + (side == 0 ? -0.5 : 0.5) * aim_flow_core_node[i];
            double xyz[3], f = NAN;
            for (int32_t k = 0; k < 3; ++k) xyz[k] = far_field->origin[k] + (R / u) * e[k];
            if (aim_eval_maxwell_bie_energy_point(state.wfn, xyz, aim_wfn_nearest_point_charge(state.wfn, xyz),
                                                  state.maxwell_scratch, &f) != AIM_OK || !isfinite(f)) return 9;
            f *= 0.5 / (u * u * u * u);
            kronrod += aim_flow_core_kweight[i] * f;
            gauss += gauss_weight[i] * f;
        }
    }
    const double scale = exp(y[3]) * outward * R;
    const double error = fabs(kronrod - gauss) * scale;
    /* relative for a large tube: near a bond path J is large and the angular weight small, and the basin's own estimate
     * carries this error with that weight */
    if (!isfinite(kronrod * scale) || !(error <= tolerance * fmax(1.0, fabs(kronrod * scale)))) return 9;
    stream->value[6] += kronrod * scale;
    stream->radial_error[6] += error;
    return 0;
}

/* The groups of equal (centre, exponent) that aim_eval_logdensity scales the density by, with the origin of the far lines.
 * The two arrays are one allocation, returned for the caller to free; NULL when it fails. */
static int32_t *aim_flow_far_create(const aim_wfn *wfn, aim_flow_far *far_field)
{
    memset(far_field, 0, sizeof(*far_field));
    const int32_t n_terms = wfn->ao_term_off[wfn->nao];
    if (n_terms < 1) return NULL;
    int32_t *map = (int32_t *)malloc(2u * (size_t)n_terms * sizeof(*map));
    if (!map) return NULL;
    int32_t *lead = map + n_terms, n_group = 0;
    for (int32_t i = 0; i < n_terms; ++i) {
        const aim_prim_term *t = &wfn->terms[i];
        int32_t k = 0;
        for (; k < n_group; ++k) {
            const aim_prim_term *s = &wfn->terms[lead[k]];
            if (s->alpha == t->alpha && s->center[0] == t->center[0] && s->center[1] == t->center[1] &&
                s->center[2] == t->center[2]) break;
        }
        if (k == n_group) lead[n_group++] = i;
        map[i] = k;
    }
    if (aim_logdensity_mark_active_groups(wfn, map, lead, n_group) != AIM_OK) { free(map); return NULL; }
    double q = 0.0;
    for (int32_t a = 0; a < wfn->n_atoms; ++a) {
        const double w = fabs(wfn->atomic_Z[a]);
        q += w;
        for (int32_t k = 0; k < 3; ++k) far_field->origin[k] += w * wfn->atom_xyz[3u * (size_t)a + (size_t)k];
    }
    for (int32_t k = 0; k < 3; ++k) far_field->origin[k] = q > 0.0 ? far_field->origin[k] / q : 0.0;
    far_field->group = map;
    far_field->lead = lead;
    far_field->n_group = n_group;
    return map;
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

    aim_flow_state state = {wfn, NULL, NULL, NULL, NULL, origin, scratch, NULL, 0, NULL};
    aim_flow_stream stream = {0};
    const double normal[3] = {0.0, 0.0, 1.0};
    double y[AIM_FLOW_DIM] = {center[0], center[1], center[2] + beta};
    int status = 0;
    if (!aim_flow_outward_speed(&state, y, normal, &stream.launch_outward, NULL)) {
        status = 2;
    } else {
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
    for (int32_t i = 0; i < AIM_FLOW_BASE_PROPERTIES; ++i) {
        const double value = i == 0 ? result->N : i == 4 ? result->G : i == 5 ? result->K : 0.0;
        const double error = result->estimated_error[i];
        const double scale = i == 0 ? 1.0 : fmax(1.0, fabs(value));
        if (!isfinite(value) || !isfinite(error)) max_scaled_error = INFINITY;
        else max_scaled_error = fmax(max_scaled_error, error / scale);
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

/* The scores are errors that agree to the noise of the evaluation (1e-10 relative) between a molecule and its rotated copy: two
 * patches whose scores agree to 2e-7 are ranked by their index, so that the order of refinement, and with it the patches that
 * the flow builds, does not depend on the noise. */
static int64_t aim_flow_rank_key(double score)
{
    if (!(score > 0.0)) return INT64_MIN / 2;
    if (!(score < DBL_MAX)) return INT64_MAX;
    return (int64_t)floor(log10(score) * 1e7);
}

static int aim_flow_patch_rank_compare(const void *left, const void *right)
{
    const aim_flow_patch_rank *a = (const aim_flow_patch_rank *)left;
    const aim_flow_patch_rank *b = (const aim_flow_patch_rank *)right;
    const int64_t ka = aim_flow_rank_key(a->score), kb = aim_flow_rank_key(b->score);
    if (ka != kb) return ka > kb ? -1 : 1;
    return a->index < b->index ? -1 : a->index > b->index;
}

/* the images of the first base_n samples of a vector under the operations of the sector but the identity */
static int aim_flow_push_sector_images(aim_flow_sample_vec *vec, size_t base_n, const aim_flow_sector *sector)
{
    for (int32_t k = 1; k < sector->n_ops; ++k) {
        for (size_t u = 0; u < base_n; ++u) {
            double pt[3];
            aim_flow_sector_point(sector, k, &vec->xyz[3u * u], pt);
            if (!aim_flow_sample_push(vec, pt, vec->wts[u])) return 0;
        }
    }
    return 1;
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
    double *maxwell_scratch = NULL;
    if (job->scalar_bie_enabled) {
        if (!job->wfn || job->wfn->n_xc_modes < 0 || job->wfn->n_xc_modes > INT32_MAX / 3 - 1 ||
            (size_t)job->wfn->n_xc_modes + 1u > SIZE_MAX / (4u * sizeof(double))) {
            free(kinetic_scratch); free(scratch);
            for (aim_int i = begin; i < end; ++i) job->streams[i].status = 1;
            return;
        }
        maxwell_scratch = (double *)malloc(4u * ((size_t)job->wfn->n_xc_modes + 1u) * sizeof(double));
        if (!maxwell_scratch) {
            free(kinetic_scratch); free(scratch);
            for (aim_int i = begin; i < end; ++i) job->streams[i].status = 1;
            return;
        }
    }
    if ((size_t)job->max_radial_panels > SIZE_MAX / sizeof(aim_flow_radial_panel)) {
        free(maxwell_scratch); free(kinetic_scratch); free(scratch);
        for (aim_int i = begin; i < end; ++i) job->streams[i].status = 1;
        return;
    }
    aim_flow_radial_panel *radial_panels = (aim_flow_radial_panel *)malloc(
        (size_t)job->max_radial_panels * sizeof(*radial_panels));
    if (!radial_panels) {
        free(maxwell_scratch);
        free(kinetic_scratch);
        free(scratch);
        for (aim_int i = begin; i < end; ++i) job->streams[i].status = 1;
        return;
    }
    aim_flow_state state = {
        .wfn = job->wfn,
        .source = job->source,
        .kinetic_eval = job->kinetic_eval,
        .kinetic_user = job->kinetic_user,
        .kinetic_scratch = kinetic_scratch,
        .origin = job->origin,
        .scratch = scratch,
        .maxwell_scratch = maxwell_scratch,
        .scalar_bie_enabled = job->scalar_bie_enabled
    };
    aim_flow_far far_field;
    int32_t *far_map = NULL;
    memset(&far_field, 0, sizeof(far_field));
    if (state.scalar_bie_enabled == 2) {
        far_map = aim_flow_far_create(job->wfn, &far_field);
        if (far_map) far_field.scratch = (double *)malloc((4u * (size_t)job->wfn->nao + (size_t)far_field.n_group) * sizeof(double));
        if (!far_field.scratch) {
            free(far_map); free(radial_panels); free(maxwell_scratch); free(kinetic_scratch); free(scratch);
            for (aim_int i = begin; i < end; ++i) job->streams[i].status = 1;
            return;
        }
    }
    aim_flow_sample_vec ray_vec = {NULL, NULL, 0, 0};
    aim_flow_sample_vec sym_vec = {NULL, NULL, 0, 0};
    const aim_flow_sector *sector = job->sector;
    /* A sink that integrates scalar invariants of the stabilizer takes the sector samples once, each with the weight of
     * the images of the subgroup that it would otherwise be given: the sum of w f over the images of a point is
     * fold w f for an invariant f. Every other sink is given the images. */
    const int32_t fold = (job->fold_samples != 0 && sector->fold > 1) ? 1 : 0;
    const double fold_w = fold ? (double)sector->fold : 1.0;
    const int32_t push_images = (sector->fold > 1 && !fold) ? 1 : 0;
    const size_t rays_per_patch = AIM_FLOW_ANGULAR_ORDER * AIM_FLOW_ANGULAR_ORDER;
    for (aim_int index = begin; index < end; ++index) {
        aim_flow_stream *stream = &job->streams[index];
        if (job->deadline_ns > 0 && aim_sym_now_ns() > job->deadline_ns) {
            *job->deadline_cut = 1;
            stream->status = 10;
            continue;
        }
        const aim_flow_patch *patch = &job->patches[job->indices[(size_t)index / rays_per_patch]];
        const size_t q = (size_t)index % rays_per_patch;
        const int32_t polar_node = (int32_t)(q / AIM_FLOW_ANGULAR_ORDER);
        const int32_t azimuth_node = (int32_t)(q % AIM_FLOW_ANGULAR_ORDER);
        const double t = aim_flow_angular_coordinate(patch->lo[0], patch->hi[0], polar_node);
        const double phi = job->rotation +
            aim_flow_angular_coordinate(patch->lo[1], patch->hi[1], azimuth_node);
        double z, r, angular_jacobian;
        aim_flow_chart_polar(sector->n_lo, sector->n_hi, t, &z, &r, &angular_jacobian);
        /* Closer to a bond path than aim_flow_axis_angle the rounding of the gradient, not the angle, decides where a line
         * leaves the saddle, and with q = 0.2 these lines still carry 5e-4 electrons. The integrals of a line go as
         * theta^(q - 2) there: the line is traced at aim_flow_axis_angle and weighted by that power. */
        const double q_axis = z < 0.0 ? sector->q_lo : sector->q_hi;
        if (q_axis > 0.0 && r < aim_flow_axis_angle) {
            angular_jacobian *= pow(r / aim_flow_axis_angle, q_axis - 2.0);
            r = aim_flow_axis_angle;
        }
        const double x = r * cos(phi), y = r * sin(phi);
        double normal[3];
        for (int32_t k = 0; k < 3; ++k) {
            normal[k] = z * job->pole[k] + x * job->right[k] + y * job->up[k];
        }
        double flow_y[AIM_FLOW_DIM] = {0.0};
        for (int32_t j = 0; j < 3; ++j) flow_y[j] = job->center[j] + job->beta * normal[j];
        if (!aim_flow_outward_speed(&state, flow_y, normal, &stream->launch_outward, NULL)) {
            stream->status = 2;
            continue;
        }
        if (!(stream->launch_outward > 0.0)) { stream->status = 2; continue; }
        flow_y[3] = log(job->beta * job->beta * stream->launch_outward);
        const int do_collect = (job->collect_samples != 0);
        aim_flow_sample_vec *active_vec = do_collect ? &stream->samples : (job->sample_sink ? &ray_vec : NULL);
        if (active_vec) active_vec->len = 0;
        stream->status = aim_flow_trace(&state, flow_y, job->cutoff, job->step_tolerance, stream, active_vec);
        aim_flow_note_line_end(job->source, flow_y, stream->status);
        if (!stream->status) {
            const double radial_tolerance = patch->radial_tolerance > 0.0
                ? patch->radial_tolerance : job->radial_tolerance;
            stream->status = aim_flow_integrate_core(&state, job->center, normal, job->beta,
                                                        radial_tolerance, job->max_radial_panels,
                                                        radial_panels, stream, active_vec);
            if (stream->status) continue;
            if (state.scalar_bie_enabled == 2 && stream->left_through_cutoff) {
                stream->status = aim_flow_integrate_exterior(&state, &far_field, flow_y, job->step_tolerance, radial_tolerance, stream);
                if (stream->status) continue;
            }
            for (int32_t m = 0; m < AIM_FLOW_PROPERTIES; ++m) {
                stream->value[m] *= angular_jacobian;
                stream->radial_error[m] *= angular_jacobian;
                stream->trajectory_error[m] *= angular_jacobian;
            }
            if (do_collect && stream->samples.len > 0) {
                const double base_measure = 0.25 * (patch->hi[0] - patch->lo[0]) * (patch->hi[1] - patch->lo[1]);
                const double ray_unit_w = base_measure * aim_flow_angular_k[polar_node] *
                                          aim_flow_angular_k[azimuth_node] * angular_jacobian * fold_w;
                for (size_t u = 0; u < stream->samples.len; ++u) stream->samples.wts[u] *= ray_unit_w;
                if (push_images && !aim_flow_push_sector_images(&stream->samples, stream->samples.len, sector)) {
                    stream->sink_status = AIM_ERR_NOMEM;
                }
            } else if (job->sample_sink && ray_vec.len > 0) {
                const double base_measure = 0.25 * (patch->hi[0] - patch->lo[0]) * (patch->hi[1] - patch->lo[1]);
                const double ray_unit_w = base_measure * aim_flow_angular_k[polar_node] *
                                          aim_flow_angular_k[azimuth_node] * angular_jacobian * fold_w;
                for (size_t u = 0; u < ray_vec.len; ++u) ray_vec.wts[u] *= ray_unit_w;
                if (!push_images) {
                    int32_t rc = job->sample_sink(job->basin_idx, job->atom_idx, tid, (aim_int)ray_vec.len,
                                                  ray_vec.xyz, ray_vec.wts, job->sample_user);
                    if (rc != AIM_OK) stream->sink_status = rc;
                } else {
                    sym_vec.len = 0;
                    for (int32_t k = 0; k < sector->n_ops && stream->sink_status == AIM_OK; ++k) {
                        for (size_t u = 0; u < ray_vec.len; ++u) {
                            double pt[3];
                            aim_flow_sector_point(sector, k, &ray_vec.xyz[3u * u], pt);
                            if (!aim_flow_sample_push(&sym_vec, pt, ray_vec.wts[u])) {
                                stream->sink_status = AIM_ERR_NOMEM;
                                break;
                            }
                        }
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
    free(far_field.scratch);
    free(far_map);
    free(sym_vec.xyz);
    free(sym_vec.wts);
    free(ray_vec.xyz);
    free(ray_vec.wts);
    free(maxwell_scratch);
    free(radial_panels);
    free(kinetic_scratch);
    free(scratch);
}

static int aim_flow_evaluate_patches_ext(aim_ctx *ctx, const aim_wfn *wfn,
                                           const aim_density_source *source,
                                           const double center[3], const double origin[3], double beta,
                                           double rotation, const aim_flow_sector *sector, double cutoff,
                                           double step_tolerance, double radial_tolerance, int32_t max_radial_panels,
                                           int32_t basin_idx, int32_t atom_idx,
                                           aim_flow_sample_sink_fn sample_sink, void *sample_user,
                                           int32_t collect_samples, int32_t fold_samples,
                                           int32_t scalar_bie_enabled,
                                           aim_flow_patch *patches, size_t patch_count, const size_t *indices,
                                           double counts[4])
{
    const size_t rays_per_patch = AIM_FLOW_ANGULAR_ORDER * AIM_FLOW_ANGULAR_ORDER;
    if (!sector || patch_count > SIZE_MAX / rays_per_patch) return AIM_ERR_RANGE;
    const size_t stream_count = patch_count * rays_per_patch;
    aim_flow_stream *streams = (aim_flow_stream *)calloc(stream_count, sizeof(*streams));
    if (!streams) return AIM_ERR_NOMEM;

    aim_flow_eval_job job;
    memset(&job, 0, sizeof(job));
    job.wfn = wfn; job.source = source;
    if (ctx && (!source || source != &ctx->guide)) {
        job.kinetic_eval = ctx->kinetic_eval;
        job.kinetic_user = ctx->kinetic_user;
        job.kinetic_n_scratch = ctx->kinetic_n_scratch;
    }
    job.center = center; job.origin = origin; job.beta = beta;
    job.rotation = rotation; job.cutoff = cutoff; job.step_tolerance = step_tolerance;
    job.radial_tolerance = radial_tolerance;
    job.sector = sector;
    job.basin_idx = basin_idx;
    job.atom_idx = atom_idx;
    job.sample_sink = sample_sink;
    job.sample_user = sample_user;
    job.collect_samples = collect_samples;
    job.fold_samples = fold_samples;
    job.scalar_bie_enabled = scalar_bie_enabled;
    if (ctx && scalar_bie_enabled == 2 && ctx->bie_deadline_ns > 0) {
        job.deadline_ns = ctx->bie_deadline_ns;
        job.deadline_cut = &ctx->bie_budget_cut;
    }
    job.max_radial_panels = max_radial_panels;
    job.patches = patches; job.indices = indices; job.patch_count = patch_count; job.streams = streams;
    /* the chart of the wedge: pole e3, azimuth from e1 towards e2 */
    for (int32_t k = 0; k < 3; ++k) {
        job.right[k] = sector->frame[k];
        job.up[k] = sector->frame[3 + k];
        job.pole[k] = sector->frame[6 + k];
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
    const int32_t do_cache = (collect_samples != 0);
    for (size_t i = 0; i < patch_count; ++i) {
        aim_flow_patch *patch = &patches[indices[i]];
        free(patch->sample_xyz);
        free(patch->sample_wts);
        patch->sample_xyz = NULL;
        patch->sample_wts = NULL;
        patch->sample_len = 0;
        patch->samples_cached = 0;
        double embedded[2][AIM_FLOW_PROPERTIES] = {{0.0}};
        const double sector_weight = (double)sector->fold;
        const double measure = sector_weight * 0.25 * (patch->hi[0] - patch->lo[0]) *
                               (patch->hi[1] - patch->lo[1]);
        patch->failed = 0;
        memset(patch->value, 0, sizeof(patch->value));
        memset(patch->radial_error, 0, sizeof(patch->radial_error));
        memset(patch->trajectory_error, 0, sizeof(patch->trajectory_error));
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
                    patch->trajectory_error[m] += measure * kw_j * kw_k * stream->trajectory_error[m];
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
        /* The integral of a vector over the sphere is the sum of its integrals over the images of the wedge, R_k d, which is
         * |H| P d for the average P of the operations: the dipole of the patch, weighted by the fold, and the same
         * dipole by each of the embedded rules, are projected onto the vectors that the whole stabilizer fixes before the
         * rules are compared, so that the error of a patch is that of the component that survives (the same for a molecule
         * in any orientation) and not of the components that the stabilizer removes. */
        if (sector->fold > 1) {
            double pv[3], pe0[3], pe1[3], pr[3];
            aim_flow_sector_project(sector, &patch->value[1], pv);
            aim_flow_sector_project(sector, &embedded[0][1], pe0);
            aim_flow_sector_project(sector, &embedded[1][1], pe1);
            aim_flow_sector_project_error(sector, &patch->radial_error[1], pr);
            memcpy(&patch->value[1], pv, sizeof(pv));
            memcpy(&embedded[0][1], pe0, sizeof(pe0));
            memcpy(&embedded[1][1], pe1, sizeof(pe1));
            memcpy(&patch->radial_error[1], pr, sizeof(pr));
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
                                       double rotation, const aim_flow_sector *sector, double cutoff,
                                       double step_tolerance, double radial_tolerance, int32_t max_radial_panels,
                                       int32_t basin_idx, int32_t atom_idx,
                                       aim_flow_sample_sink_fn sample_sink, void *sample_user, int32_t fold_samples,
                                      int32_t scalar_bie_enabled,
                                       aim_flow_patch *patches, size_t patch_count, const size_t *indices,
                                       double counts[4])
{
    return aim_flow_evaluate_patches_ext(ctx, wfn, source, center, origin, beta, rotation, sector,
                                           cutoff, step_tolerance, radial_tolerance, max_radial_panels,
                                           basin_idx, atom_idx,
                                           sample_sink, sample_user, 0, fold_samples, scalar_bie_enabled,
                                           patches, patch_count, indices,
                                           counts);
}

/* The initial patches: a grid of cells in the chart's (t, phi) rectangle, uniform and then cut along the lines that run
 * through the directions towards the other attractors (the singular directions of the flow, see aim_flow_sector_cuts): a cut
 * near a line of the uniform grid moves that line onto it, otherwise it is added. */
enum { AIM_FLOW_GRID_MAX_CELLS = 40 };
typedef struct aim_flow_grid {
    int32_t n_t, n_az;                              /* cells */
    double t_edge[AIM_FLOW_GRID_MAX_CELLS + 1];
    double phi_edge[AIM_FLOW_GRID_MAX_CELLS + 1];
} aim_flow_grid;

static int32_t aim_flow_grid_axis(double lo, double hi, int32_t n_uniform, const double *cuts, int32_t n_cuts, double *edge)
{
    if (n_uniform < 1) n_uniform = 1;
    if (n_uniform > AIM_FLOW_GRID_MAX_CELLS) n_uniform = AIM_FLOW_GRID_MAX_CELLS;
    int32_t n = n_uniform;
    for (int32_t i = 0; i <= n; ++i) edge[i] = lo + (hi - lo) * (double)i / (double)n;
    edge[n] = hi;
    for (int32_t c = 0; c < n_cuts; ++c) {
        const double x = cuts[c];
        if (!(x > lo && x < hi)) continue;
        int32_t near_idx = -1;
        double near_gap = 1e300;
        for (int32_t i = 1; i < n; ++i) {
            const double gap = fabs(edge[i] - x);
            const double cell = fmin(edge[i] - edge[i - 1], edge[i + 1] - edge[i]);
            if (gap < 0.3 * cell && gap < near_gap) { near_idx = i; near_gap = gap; }
        }
        int dup = 0;
        for (int32_t i = 0; i <= n; ++i) if (fabs(edge[i] - x) < 1e-9 * (hi - lo)) dup = 1;
        if (dup) continue;
        if (near_idx >= 0) { edge[near_idx] = x; continue; }
        if (n >= AIM_FLOW_GRID_MAX_CELLS) continue;
        int32_t j = n;
        while (j > 0 && edge[j] > x) { edge[j + 1] = edge[j]; --j; }
        edge[j + 1] = x;
        ++n;
    }
    /* the edges of a moved line stay in order: a cut moves the nearest line only within 0.3 of the smaller cell */
    return n;
}

static void aim_flow_grid_build(const aim_flow_sector *sector, int32_t n_polar, int32_t n_azimuth,
                                  const double *sing, int32_t n_sing, aim_flow_grid *grid)
{
    double t_cuts[AIM_FLOW_GRID_MAX_CELLS], phi_cuts[AIM_FLOW_GRID_MAX_CELLS];
    int32_t n_t = 0, n_p = 0;
    if (sing && n_sing > 0) {
        aim_flow_sector_cuts(sector, sing, n_sing, t_cuts, &n_t, phi_cuts, &n_p, AIM_FLOW_GRID_MAX_CELLS);
    }
    memset(grid, 0, sizeof(*grid));
    grid->n_t = aim_flow_grid_axis(sector->t_lo, sector->t_hi, n_polar, t_cuts, n_t, grid->t_edge);
    grid->n_az = aim_flow_grid_axis(sector->phi_lo, sector->phi_hi, n_azimuth, phi_cuts, n_p, grid->phi_edge);
}

static void aim_flow_init_grid_patches(const aim_flow_grid *grid, aim_flow_patch *patches, size_t *patch_count_out)
{
    int32_t i = 0;
    for (int32_t it = 0; it < grid->n_t; ++it) {
        for (int32_t ip = 0; ip < grid->n_az; ++ip, ++i) {
            aim_flow_patch *patch = &patches[i];
            memset(patch, 0, sizeof(*patch));
            patch->lo[0] = grid->t_edge[it];
            patch->hi[0] = grid->t_edge[it + 1];
            patch->lo[1] = grid->phi_edge[ip];
            patch->hi[1] = grid->phi_edge[ip + 1];
        }
    }
    *patch_count_out = (size_t)i;
}

static void aim_flow_tally_patches(const aim_flow_patch *patches, size_t patch_count, int32_t n_props,
                                     aim_flow_patch_rank *rank,
                                     double value[AIM_FLOW_PROPERTIES], double error[AIM_FLOW_PROPERTIES],
                                     double angular_error[AIM_FLOW_PROPERTIES],
                                     double radial_error[AIM_FLOW_PROPERTIES],
                                     double trajectory_error[AIM_FLOW_PROPERTIES],
                                     int32_t *failed_out, double *max_scaled_error_out,
                                     double *max_scaled_radial_error_out)
{
    memset(value, 0, AIM_FLOW_PROPERTIES * sizeof(double));
    memset(error, 0, AIM_FLOW_PROPERTIES * sizeof(double));
    memset(angular_error, 0, AIM_FLOW_PROPERTIES * sizeof(double));
    memset(radial_error, 0, AIM_FLOW_PROPERTIES * sizeof(double));
    memset(trajectory_error, 0, AIM_FLOW_PROPERTIES * sizeof(double));
    int32_t failed = 0;
    for (size_t i = 0; i < patch_count; ++i) {
        const aim_flow_patch *patch = &patches[i];
        failed += patch->failed;
        for (int32_t m = 0; m < AIM_FLOW_PROPERTIES; ++m) {
            value[m] += patch->value[m];
            angular_error[m] += patch->error[0][m] + patch->error[1][m];
            radial_error[m] += patch->radial_error[m];
            trajectory_error[m] += patch->trajectory_error[m];
            error[m] += patch->error[0][m] + patch->error[1][m] + patch->radial_error[m] +
                        patch->trajectory_error[m];
        }
    }
    for (size_t i = 0; i < patch_count; ++i) {
        const aim_flow_patch *patch = &patches[i];
        double pe[AIM_FLOW_PROPERTIES];
        for (int32_t m = 0; m < AIM_FLOW_PROPERTIES; ++m) {
            pe[m] = patch->error[0][m] + patch->error[1][m] + patch->radial_error[m] +
                    patch->trajectory_error[m];
        }
        double score = 0.0;
        for (int32_t m = 0; m < n_props; ++m) {
            const double scale = (m == 0 || (m == 6 && n_props > AIM_FLOW_BASE_PROPERTIES))
                ? 1.0 : fmax(1.0, fabs(value[m]));
            score = fmax(score, pe[m] / scale);
        }
        rank[i] = (aim_flow_patch_rank){patch->failed ? DBL_MAX : score, i};
    }
    double max_err = 0.0, max_rad = 0.0;
    for (int32_t m = 0; m < n_props; ++m) {
        const double scale = (m == 0 || (m == 6 && n_props > AIM_FLOW_BASE_PROPERTIES))
            ? 1.0 : fmax(1.0, fabs(value[m]));
        max_err = fmax(max_err, error[m] / scale);
        max_rad = fmax(max_rad, radial_error[m] / scale);
    }
    *failed_out = failed;
    *max_scaled_error_out = max_err;
    *max_scaled_radial_error_out = max_rad;
}

static size_t aim_flow_select_radial_patches(aim_flow_patch *patches, size_t patch_count,
                                               int32_t n_props,
                                               const double value[AIM_FLOW_PROPERTIES],
                                               const double radial_error[AIM_FLOW_PROPERTIES],
                                               double population_tolerance, double base_radial_tolerance,
                                               aim_flow_patch_rank *rank, size_t *indices)
{
    const double target = 0.25 * population_tolerance;
    double need[AIM_FLOW_PROPERTIES] = {0.0};
    double selected[AIM_FLOW_PROPERTIES] = {0.0};
    int32_t any_need = 0;
    for (int32_t m = 0; m < n_props; ++m) {
        const double scale = (m == 0 || (m == 6 && n_props > AIM_FLOW_BASE_PROPERTIES))
            ? 1.0 : fmax(1.0, fabs(value[m]));
        const double total = radial_error[m] / scale;
        /* Leave a margin because a fivefold tighter tolerance is an estimate-based target, not an error identity. */
        need[m] = total > 0.8 * target ? (total - 0.8 * target) / 0.8 : 0.0;
        if (need[m] > 0.0) any_need = 1;
    }
    if (!any_need) return 0;

    for (size_t i = 0; i < patch_count; ++i) {
        const aim_flow_patch *patch = &patches[i];
        const double current_tolerance = patch->radial_tolerance > 0.0
            ? patch->radial_tolerance : base_radial_tolerance;
        double score = 0.0;
        if (current_tolerance > DBL_MIN * 16.0) {
            for (int32_t m = 0; m < n_props; ++m) {
                if (!(need[m] > 0.0)) continue;
                const double scale = (m == 0 || (m == 6 && n_props > AIM_FLOW_BASE_PROPERTIES))
                    ? 1.0 : fmax(1.0, fabs(value[m]));
                score += (patch->radial_error[m] / scale) / need[m];
            }
        }
        rank[i] = (aim_flow_patch_rank){score, i};
    }
    qsort(rank, patch_count, sizeof(*rank), aim_flow_patch_rank_compare);

    size_t count = 0;
    for (size_t r = 0; r < patch_count; ++r) {
        const size_t index = rank[r].index;
        if (!(rank[r].score > 0.0)) break;
        aim_flow_patch *patch = &patches[index];
        const double current_tolerance = patch->radial_tolerance > 0.0
            ? patch->radial_tolerance : base_radial_tolerance;
        const double tighter_tolerance = 0.2 * current_tolerance;
        if (!(tighter_tolerance > DBL_MIN * 16.0)) continue;
        patch->radial_tolerance = tighter_tolerance;
        indices[count++] = index;
        for (int32_t m = 0; m < n_props; ++m) {
            if (!(need[m] > 0.0)) continue;
            const double scale = (m == 0 || (m == 6 && n_props > AIM_FLOW_BASE_PROPERTIES))
                ? 1.0 : fmax(1.0, fabs(value[m]));
            selected[m] += patch->radial_error[m] / scale;
        }
        int32_t covered = 1;
        for (int32_t m = 0; m < n_props; ++m) {
            if (selected[m] < need[m]) { covered = 0; break; }
        }
        if (covered) break;
    }
    return count;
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
            const double scale = (m == 0 || (m == 6 && n_props > AIM_FLOW_BASE_PROPERTIES))
                ? 1.0 : fmax(1.0, fabs(value[m]));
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
                                       double beta, const aim_flow_sector *sector, double cutoff,
                                       double step_tolerance, double population_tolerance,
                                       const aim_flow_grid *grid,
                                       int32_t max_patches, int32_t max_radial_panels,
                                       aim_flow_patch *patches, aim_flow_patch_rank *rank,
                                       size_t *patch_count_io)
{
    const size_t initial_count = (size_t)(grid->n_t * grid->n_az);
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
    int status = aim_flow_evaluate_patches(ctx, NULL, &ctx->guide, center, origin, beta, 0.0, sector,
                                             cutoff, guide_step, guide_radial, guide_radial_panels,
                                             0, -1, NULL, NULL, 0,
                                             0,
                                             patches, *patch_count_io, init_indices, gcounts);
    free(init_indices);
    while (status == AIM_OK) {
        double value[AIM_FLOW_PROPERTIES], error[AIM_FLOW_PROPERTIES];
        double angular_error[AIM_FLOW_PROPERTIES], radial_error[AIM_FLOW_PROPERTIES];
        double trajectory_error[AIM_FLOW_PROPERTIES];
        int32_t failed = 0;
        double max_err = 0.0, max_rad = 0.0;
        aim_flow_tally_patches(patches, *patch_count_io, 4, rank, value, error, angular_error,
                                 radial_error, trajectory_error, &failed, &max_err, &max_rad);
        if (failed || max_err <= guide_tol || *patch_count_io >= cap) {
            if (failed) aim_flow_init_grid_patches(grid, patches, patch_count_io);
            return;
        }
        size_t indices[2 * AIM_FLOW_REFINE_BATCH];
        size_t batch = 0;
        status = aim_flow_split_patches(patches, rank, patch_count_io, cap, 4, value, indices, &batch);
        if (status != AIM_OK) break;
        status = aim_flow_evaluate_patches(ctx, NULL, &ctx->guide, center, origin, beta, 0.0, sector,
                                             cutoff, guide_step, guide_radial, guide_radial_panels,
                                             0, -1, NULL, NULL, 0,
                                             0,
                                             patches, 2u * batch, indices, gcounts);
    }
    aim_flow_init_grid_patches(grid, patches, patch_count_io);
}

/* One stream along `normal` from the attractor, as the patches launch them (no angular jacobian). */
static int aim_flow_single_stream(const aim_flow_state *state, const double center[3], const double normal[3],
                                    double beta, double cutoff, double step_tolerance, double radial_tolerance,
                                    int32_t max_radial_panels, aim_flow_radial_panel *panels, aim_flow_stream *stream)
{
    memset(stream, 0, sizeof(*stream));
    double flow_y[AIM_FLOW_DIM] = {0.0};
    for (int32_t j = 0; j < 3; ++j) flow_y[j] = center[j] + beta * normal[j];
    if (!aim_flow_outward_speed(state, flow_y, normal, &stream->launch_outward, NULL)) return 2;
    if (!(stream->launch_outward > 0.0)) return 2;
    flow_y[3] = log(beta * beta * stream->launch_outward);
    int status = aim_flow_trace(state, flow_y, cutoff, step_tolerance, stream, NULL);
    aim_flow_note_line_end(state->source, flow_y, status);
    if (!status) {
        status = aim_flow_integrate_core(state, center, normal, beta, radial_tolerance, max_radial_panels,
                                           panels, stream, NULL);
    }
    return status;
}

/* The run-time proof of a wedge: streams launched along the images of a direction under the operations of the
 * subgroup carry the same radial integrals of the density and of the kinetic densities. Eight directions inside the
 * wedge, every operation: the operations whose images disagree by more than `tolerance` (relative) are flagged in
 * bad[position in the stabilizer list]. Returns 1 if all agree, 0 if some do not, -1 if the check could not run. */
static int aim_flow_sector_spot_check_impl(aim_ctx *ctx, const aim_wfn *wfn, const aim_density_source *source,
                                        const double center[3], const double origin[3], double beta, double cutoff,
                                        double step_tolerance, double radial_tolerance, int32_t max_radial_panels,
                                        double tolerance, const aim_flow_sector *sector, uint8_t *bad, double *worst_out,
                                        int32_t scalar_bie_enabled)
{
    const size_t scratch_elems = source ? (source->n_scratch > 0 ? (size_t)source->n_scratch : 1u)
                                        : (wfn && wfn->nao > 0 ? 10u * (size_t)wfn->nao : 0u);
    if (scratch_elems == 0u) return -1;
    double *scratch = (double *)malloc(scratch_elems * sizeof(double));
    double *kinetic_scratch = NULL;
    const aim_kinetic_eval_fn kinetic_eval = (ctx && (!source || source != &ctx->guide)) ? ctx->kinetic_eval : NULL;
    if (kinetic_eval) {
        const size_t k_elems = ctx->kinetic_n_scratch > 0 ? (size_t)ctx->kinetic_n_scratch : 1u;
        kinetic_scratch = (double *)malloc(k_elems * sizeof(double));
    }
    double *maxwell_scratch = NULL;
    if (scalar_bie_enabled) {
        if (!wfn || wfn->n_xc_modes < 0 || wfn->n_xc_modes > INT32_MAX / 3 - 1 ||
            (size_t)wfn->n_xc_modes + 1u > SIZE_MAX / (4u * sizeof(double))) {
            free(scratch); free(kinetic_scratch);
            return -1;
        }
        maxwell_scratch = (double *)malloc(4u * ((size_t)wfn->n_xc_modes + 1u) * sizeof(double));
    }
    aim_flow_radial_panel *panels = (aim_flow_radial_panel *)malloc((size_t)max_radial_panels * sizeof(*panels));
    if (!scratch || (kinetic_eval && !kinetic_scratch) || (scalar_bie_enabled && !maxwell_scratch) || !panels) {
        free(scratch); free(kinetic_scratch); free(maxwell_scratch); free(panels);
        return -1;
    }
    aim_flow_state state = {
        .wfn = wfn, .source = source, .kinetic_eval = kinetic_eval,
        .kinetic_user = ctx ? ctx->kinetic_user : NULL, .kinetic_scratch = kinetic_scratch,
        .origin = origin, .scratch = scratch, .maxwell_scratch = maxwell_scratch,
        .scalar_bie_enabled = scalar_bie_enabled
    };
    static const double frac[8][2] = {{0.31, 0.27}, {0.73, 0.61}, {0.52, 0.83}, {0.17, 0.44},
                                      {0.88, 0.12}, {0.43, 0.67}, {0.64, 0.35}, {0.27, 0.91}};
    double worst = 0.0;
    int ok = 1, ran = 0;
    for (int d = 0; d < 8; ++d) {
        const double t = sector->t_lo + frac[d][0] * (sector->t_hi - sector->t_lo);
        const double phi = sector->phi_lo + frac[d][1] * (sector->phi_hi - sector->phi_lo);
        double u[3];
        aim_flow_sector_direction(sector, t, phi, u);
        aim_flow_stream s0;
        if (aim_flow_single_stream(&state, center, u, beta, cutoff, step_tolerance, radial_tolerance,
                                     max_radial_panels, panels, &s0) != 0) continue;
        for (int32_t k = 1; k < sector->n_ops; ++k) {
            double v[3];
            const double *R = &sector->ops[9 * k];
            v[0] = R[0] * u[0] + R[1] * u[1] + R[2] * u[2];
            v[1] = R[3] * u[0] + R[4] * u[1] + R[5] * u[2];
            v[2] = R[6] * u[0] + R[7] * u[1] + R[8] * u[2];
            aim_flow_stream sk;
            if (aim_flow_single_stream(&state, center, v, beta, cutoff, step_tolerance, radial_tolerance,
                                         max_radial_panels, panels, &sk) != 0) {
                /* a stream that fails where its image succeeds is a disagreement as well */
                bad[sector->stab_pos[k]] = 1;
                worst = fmax(worst, 1.0);
                ok = 0;
                ran = 1;
                continue;
            }
            ran = 1;
            for (int32_t m = 0; m < AIM_FLOW_PROPERTIES; ++m) {
                if (m >= 1 && m <= 3) continue; /* the dipole of a direction is a vector: it follows the operation */
                if (!isfinite(s0.value[m]) || !isfinite(sk.value[m])) continue;
                const double scale = fmax(fabs(s0.value[m]), fabs(sk.value[m]));
                const double diff = fabs(s0.value[m] - sk.value[m]);
                const double allowed = tolerance * scale + 4.0 * radial_tolerance * fmax(1.0, scale);
                if (diff > allowed) {
                    bad[sector->stab_pos[k]] = 1;
                    ok = 0;
                    if (scale > 0.0) worst = fmax(worst, diff / scale);
                }
            }
        }
    }
    free(scratch); free(kinetic_scratch); free(maxwell_scratch); free(panels);
    if (worst_out) *worst_out = worst;
    return ran ? ok : -1;
}

AIM_INTERNAL AIM_MAYBE_UNUSED int aim_flow_sector_spot_check(aim_ctx *ctx, const aim_wfn *wfn, const aim_density_source *source,
                                        const double center[3], const double origin[3], double beta, double cutoff,
                                        double step_tolerance, double radial_tolerance, int32_t max_radial_panels,
                                        double tolerance, const aim_flow_sector *sector, uint8_t *bad, double *worst_out)
{
    return aim_flow_sector_spot_check_impl(ctx, wfn, source, center, origin, beta, cutoff, step_tolerance,
        radial_tolerance, max_radial_panels, tolerance, sector, bad, worst_out, 0);
}

static double aim_flow_distance(const double a[3], const double b[3]);

/* The powers of the chart at its two poles, from the bond critical points that lie there. The basic power of 4 is raised only
 * where the bond path is the straight line from the attractor to the saddle (the transverse gradient vanishes along it), since
 * a curved path leaves the attractor in another direction than the pole. */
static void aim_flow_fit_chart(const aim_wfn *wfn, const aim_density_source *source, const double center[3],
                               const aim_flow_site *site, aim_flow_sector *sec)
{
    if (!site->cps || site->n_cps < 1) return;
    const size_t scratch_elems = source ? (source->n_scratch > 0 ? (size_t)source->n_scratch : 1u)
                                        : (wfn && wfn->nao > 0 ? 10u * (size_t)wfn->nao : 0u);
    double *scratch = scratch_elems ? (double *)malloc(scratch_elems * sizeof(double)) : NULL;
    if (!scratch) return;
    const aim_flow_state state = {.wfn = wfn, .source = source, .origin = center, .scratch = scratch};
    int32_t power[2] = {4, 1};
    double axis_q[2] = {0.0, 0.0};
    for (int32_t end = 0; end < 2; ++end) {
        if (end == 1 && sec->z_hi < 1.0) break;
        const double sign = end == 0 ? -1.0 : 1.0;
        double nearest = DBL_MAX;
        const aim_cp *saddle = NULL;
        for (int32_t i = 0; i < site->n_cps; ++i) {
            const aim_cp *cp = &site->cps[i];
            if (cp->type != AIM_CP_BOND) continue;
            const double d = aim_flow_distance(cp->xyz, center);
            if (!(d > 1e-9) || d >= nearest) continue;
            double along = 0.0;
            for (int32_t k = 0; k < 3; ++k) along += (cp->xyz[k] - center[k]) * sec->frame[6 + k] / d;
            /* a wedge that is cut at the equator holds the images of both directions of its axis at z = -1 */
            const double c = sec->z_hi < 1.0 ? fabs(along) : sign * along;
            if (c > 0.0 && 1.0 - c * c < 1e-10) { nearest = d; saddle = cp; }
        }
        if (!saddle) continue;
        power[end] = 4;
        double bend = 0.0;
        for (int32_t s = 1; s <= 3; ++s) {
            double x[3], g[3], rho = NAN, dot = 0.0, norm2 = 0.0, off2 = 0.0;
            for (int32_t k = 0; k < 3; ++k) x[k] = center[k] + 0.25 * (double)s * (saddle->xyz[k] - center[k]);
            aim_flow_fields(&state, x, &rho, g, NULL, NULL, NULL, NULL);
            for (int32_t k = 0; k < 3; ++k) {
                dot += g[k] * (saddle->xyz[k] - center[k]) / nearest;
                norm2 += g[k] * g[k];
            }
            for (int32_t k = 0; k < 3; ++k) {
                const double off = g[k] - dot * (saddle->xyz[k] - center[k]) / nearest;
                off2 += off * off;
            }
            bend = fmax(bend, norm2 > 0.0 ? sqrt(off2 / norm2) : 1.0);
        }
        if (bend <= 1e-6 && saddle->hess_eig[0] < 0.0) {
            const double *eig = saddle->hess_eig;
            const double q = eig[2] / -eig[0];
            power[end] = aim_flow_chart_power(q);
            /* one power of the angle for every azimuth: an axial saddle, on a path that is straight to the rounding */
            if (bend <= 1e-12 && eig[1] - eig[0] <= 1e-6 * -eig[0]) axis_q[end] = q;
        }
    }
    free(scratch);
    if (power[0] != 4 || power[1] != 1) aim_flow_sector_set_chart(sec, power[0], power[1]);
    sec->q_lo = axis_q[0];
    sec->q_hi = axis_q[1];
}

static int aim_flow_integrate_one(aim_ctx *ctx, const aim_wfn *wfn,
                                    const aim_density_source *source,
                                    const double center[3], const double origin[3], double beta,
                                    const double chart_direction[3], double cutoff, double step_tolerance,
                                    double population_tolerance, int32_t max_patches, int32_t max_radial_panels,
                                    const aim_flow_site *site,
                                    int32_t basin_idx, int32_t n_attractors,
                                    aim_flow_sample_sink_fn sample_sink, void *sample_user, int32_t fold_samples,
                                    int32_t *fold_used, aim_basin_flow_result *result,
                                    const aim_flow_scalar_bie_control *scalar_bie,
                                    aim_flow_scalar_bie_result *bie_out)
{
    const int32_t scalar_bie_enabled = scalar_bie && scalar_bie->enabled ? (scalar_bie->close_exterior ? 2 : 1) : 0;
    const double target_tolerance = scalar_bie_enabled
        ? fmin(population_tolerance, scalar_bie->absolute_tolerance) : population_tolerance;
    if (fold_used) *fold_used = 1;
    int32_t initial_polar_patches = (result->atom_index < 0)
        ? (population_tolerance >= 5e-3 ? 16 : 32)
        : (population_tolerance >= 5e-4 ? 2 : 4);
    int32_t base_azimuth_patches = (result->atom_index < 0 || population_tolerance < 5e-4) ? 8 : 4;
    if (max_patches < 1 || max_patches > 1048576 || !(beta > 0.0) || !(cutoff > 0.0) ||
        !(step_tolerance > 0.0) || !(population_tolerance > 0.0) || !(target_tolerance > 0.0)) return AIM_ERR_ARG;
    if (!source && !scalar_bie_enabled && !sample_sink && result->atom_index == 0 && aim_flow_has_spherical_density(wfn, center) &&
        origin[0] == center[0] && origin[1] == center[1] && origin[2] == center[2]) {
        return aim_flow_integrate_spherical(wfn, center, origin, beta, cutoff, step_tolerance,
                                               population_tolerance, max_radial_panels, result);
    }
    double radial_tolerance = target_tolerance / (16.0 * AIM_PI);
    /* The wedge of the stabilizer of this attractor, proved on streams before it is used: a subgroup whose images
     * disagree is reduced by the operations that disagree (and closed) until it holds, down to the whole sphere. */
    aim_flow_sector sec = {0};
    {
        int32_t stab[AIM_SYM_MAX_OPS];
        int32_t n_stab = 0;
        if (site && site->grp && site->stab && site->n_stab > 1 && site->n_stab <= AIM_SYM_MAX_OPS) {
            memcpy(stab, site->stab, (size_t)site->n_stab * sizeof(int32_t));
            n_stab = site->n_stab;
        }
        const int32_t n_stab_start = n_stab;
        double worst_rel = 0.0;
        int proved = 0;
        for (int attempt = 0; attempt < 8 && n_stab > 1; ++attempt) {
            (void)aim_flow_sector_build(site->grp, stab, n_stab, center, chart_direction, site->sing, site->n_sing, &sec);
            if (sec.fold <= 1) break;
            uint8_t bad[AIM_SYM_MAX_OPS];
            memset(bad, 0, sizeof(bad));
            double w = 0.0;
            const int ok = aim_flow_sector_spot_check_impl(ctx, wfn, source, center, origin, beta, cutoff, step_tolerance,
                                                        radial_tolerance, max_radial_panels,
                                                        fmax(10.0 * target_tolerance, 1e-6), &sec, bad, &w,
                                                        scalar_bie_enabled);
            if (ok == 1) { proved = 1; break; }
            if (ok < 0) break; /* the check could not run: the wedge is not used */
            worst_rel = fmax(worst_rel, w);
            uint8_t keep[AIM_SYM_MAX_OPS];
            memset(keep, 0, sizeof(keep));
            for (int32_t k = 0; k < n_stab; ++k) keep[stab[k]] = bad[k] ? 0 : 1;
            keep[0] = 1;
            (void)aim_sym_keep_closure(site->grp, keep, NULL);
            int32_t n_new = 0;
            for (int32_t k = 0; k < n_stab; ++k) {
                if (keep[stab[k]]) stab[n_new++] = stab[k];
            }
            if (n_new >= n_stab) { n_stab = 1; break; } /* no progress: the symmetry of this basin is not used */
            n_stab = n_new;
        }
        if (n_stab < n_stab_start && site && site->grp) {
            aim_sym_state_note_wedge(ctx, n_stab_start, n_stab, worst_rel);
        }
        if (!proved) aim_flow_sector_full(center, chart_direction, &sec);
        if (site) aim_flow_fit_chart(wfn, source, center, site, &sec);
    }
    if (fold_used) *fold_used = sec.fold;
    const double span_fraction = (sec.phi_hi - sec.phi_lo) / (2.0 * AIM_PI);
    int32_t initial_azimuth_patches = (int32_t)floor((double)base_azimuth_patches * span_fraction + 0.5);
    if (initial_azimuth_patches < 1) initial_azimuth_patches = 1;
    aim_flow_grid grid;
    aim_flow_grid_build(&sec, initial_polar_patches, initial_azimuth_patches, site ? site->sing : NULL,
                        site ? site->n_sing : 0, &grid);
    const int32_t initial_count = grid.n_t * grid.n_az;
    if (max_patches < initial_count) return AIM_ERR_CONVERGE;
    aim_flow_patch *patches = (aim_flow_patch *)calloc((size_t)max_patches, sizeof(*patches));
    aim_flow_patch_rank *rank = (aim_flow_patch_rank *)calloc((size_t)max_patches, sizeof(*rank));
    size_t *work_indices = (size_t *)malloc((size_t)max_patches * sizeof(*work_indices));
    if (!patches || !rank || !work_indices) {
        free(patches); free(rank); free(work_indices);
        return AIM_ERR_NOMEM;
    }
    size_t patch_count = 0;
    aim_flow_init_grid_patches(&grid, patches, &patch_count);
    double counts[4] = {0.0, 0.0, 1.0, 0.0};
    if (ctx && ctx->has_guide && ctx->guide.eval && max_patches >= 4 * initial_count) {
        aim_flow_guide_prerefine(ctx, center, origin, beta, &sec, cutoff, step_tolerance,
                                   population_tolerance, &grid,
                                   max_patches, max_radial_panels,
                                   patches, rank, &patch_count);
    }
    const double b_scale = (n_attractors > 0) ? (double)n_attractors : 1.0;
    const double b_base = (double)basin_idx / b_scale;
    const double b_span = 1.0 / b_scale;
    const int32_t do_cache = (sample_sink != NULL);
    if (ctx && ctx->progress_fn) {
        char dbuf[96];
        (void)snprintf(dbuf, sizeof(dbuf), "basin %d/%d (%zu/%d patches)",
                       (int)(basin_idx + 1), (int)n_attractors, patch_count, (int)max_patches);
        aim_report_progress(ctx, "basins", b_base + 0.02 * b_span, basin_idx, n_attractors, dbuf);
    }
    for (size_t i = 0; i < patch_count; ++i) work_indices[i] = i;
    int status = aim_flow_evaluate_patches_ext(ctx, wfn, source, center, origin, beta, 0.0, &sec,
                                                   cutoff, step_tolerance, radial_tolerance, max_radial_panels,
                                                   basin_idx, result->atom_index,
                                                   NULL, NULL, do_cache, fold_samples, scalar_bie_enabled,
                                                   patches, patch_count, work_indices, counts);
    const int32_t has_kinetic = !source || (ctx && ctx->kinetic_eval);
    const int32_t n_props = scalar_bie_enabled ? AIM_FLOW_PROPERTIES
                                                  : (has_kinetic ? AIM_FLOW_BASE_PROPERTIES : 4);
    double value[AIM_FLOW_PROPERTIES] = {0.0};
    double error[AIM_FLOW_PROPERTIES] = {0.0};
    double angular_error[AIM_FLOW_PROPERTIES] = {0.0};
    double radial_error[AIM_FLOW_PROPERTIES] = {0.0};
    double trajectory_error[AIM_FLOW_PROPERTIES] = {0.0};
    int32_t failed = 0;
    while (status == AIM_OK) {
        double max_scaled_error = 0.0;
        double max_scaled_radial_error = 0.0;
        aim_flow_tally_patches(patches, patch_count, n_props, rank, value, error, angular_error,
                                 radial_error, trajectory_error, &failed,
                                 &max_scaled_error, &max_scaled_radial_error);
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
        /* Tighten only angular patches that account for the radial-error budget, carrying each patch's tighter
         * GK15/G7 target forward if it is later split. */
        if (!failed && max_scaled_radial_error > 0.25 * target_tolerance) {
            const size_t radial_batch = aim_flow_select_radial_patches(
                patches, patch_count, n_props, value, radial_error, target_tolerance,
                radial_tolerance, rank, work_indices);
            if (radial_batch > 0u) {
                status = aim_flow_evaluate_patches_ext(ctx, wfn, source, center, origin, beta, 0.0, &sec,
                                                           cutoff, step_tolerance, radial_tolerance, max_radial_panels,
                                                           basin_idx, result->atom_index,
                                                           NULL, NULL, do_cache, fold_samples, scalar_bie_enabled,
                                                           patches, radial_batch,
                                                           work_indices, counts);
                continue;
            }
        }
        if (!failed && max_scaled_error <= target_tolerance) break;
        if (patch_count == (size_t)max_patches) { status = AIM_ERR_CONVERGE; break; }
        size_t indices[2 * AIM_FLOW_REFINE_BATCH];
        size_t batch = 0;
        status = aim_flow_split_patches(patches, rank, &patch_count, (size_t)max_patches, n_props,
                                          value, indices, &batch);
        if (status != AIM_OK) break;
        status = aim_flow_evaluate_patches_ext(ctx, wfn, source, center, origin, beta, 0.0, &sec,
                                                   cutoff, step_tolerance, radial_tolerance, max_radial_panels,
                                                   basin_idx, result->atom_index,
                                                   NULL, NULL, do_cache, fold_samples, scalar_bie_enabled,
                                                   patches, 2 * batch, indices, counts);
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
            int sink_rc = aim_flow_evaluate_patches(ctx, wfn, source, center, origin, beta, 0.0, &sec,
                                                      cutoff, step_tolerance, radial_tolerance, max_radial_panels,
                                                      basin_idx, result->atom_index,
                                                      sample_sink, sample_user, fold_samples, scalar_bie_enabled,
                                                      patches, patch_count,
                                                      work_indices, leaf_counts);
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
    memcpy(result->estimated_error, error, sizeof(result->estimated_error));
    memcpy(result->estimated_angular_error, angular_error, sizeof(result->estimated_angular_error));
    memcpy(result->estimated_radial_error, radial_error, sizeof(result->estimated_radial_error));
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
    double base_max_scaled_error = 0.0;
    for (int32_t m = 0; m < n_props; ++m) {
        const double scale = (m == 0 || (m == 6 && n_props > AIM_FLOW_BASE_PROPERTIES))
            ? 1.0 : fmax(1.0, fabs(value[m]));
        if (m < AIM_FLOW_BASE_PROPERTIES) {
            if (!isfinite(value[m]) || !isfinite(error[m])) base_max_scaled_error = INFINITY;
            else base_max_scaled_error = fmax(base_max_scaled_error, error[m] / scale);
        }
    }
    if (bie_out) {
        bie_out->finite_volume = scalar_bie_enabled ? value[6] : NAN;
        if (scalar_bie) memcpy(bie_out->tail_origin, scalar_bie->tail_origin, sizeof(bie_out->tail_origin));
        else memset(bie_out->tail_origin, 0, sizeof(bie_out->tail_origin));
        bie_out->tail_radius = scalar_bie ? scalar_bie->tail_radius : NAN;
        bie_out->radial_error_estimate = scalar_bie_enabled ? radial_error[6] : NAN;
        bie_out->angular_error_estimate = scalar_bie_enabled ? angular_error[6] : NAN;
        bie_out->trajectory_error_estimate = scalar_bie_enabled ? trajectory_error[6] : NAN;
        bie_out->tail_abs_bound = (scalar_bie && isfinite(scalar_bie->outer_field_abs_bound) &&
                                   scalar_bie->outer_field_abs_bound >= 0.0)
            ? scalar_bie->outer_field_abs_bound : INFINITY;
        bie_out->finite_converged = scalar_bie_enabled && isfinite(value[6]) && isfinite(error[6]) &&
            error[6] <= scalar_bie->absolute_tolerance &&
            (status == AIM_OK || status == AIM_ERR_CONVERGE) && failed == 0;
        /* Without the exterior the lines stop at density_cutoff, not at a common sphere: no estimate of the full domain. */
        bie_out->tail_covered = scalar_bie_enabled == 2 && failed == 0;
        if (bie_out->tail_covered) bie_out->tail_abs_bound = 0.0;
        bie_out->total_error_estimate = bie_out->tail_covered ? error[6] : INFINITY;
        bie_out->converged = bie_out->tail_covered && bie_out->finite_converged;
        bie_out->status = bie_out->converged ? AIM_OK : AIM_ERR_CONVERGE;
    }
    result->converged = (status == AIM_OK || status == AIM_ERR_CONVERGE) && failed == 0 &&
                        base_max_scaled_error <= population_tolerance;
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

/* The images of the attractors under every operation of grp: image[op * n + a] is the attractor that op takes a to
 * (a nucleus to the attractor of its image nucleus, a non-nuclear attractor to a non-nuclear one), dev[op] the largest
 * distance of an image from the attractor it was matched with (the nearest label-compatible one, whether or not that is
 * within tol), valid[op] whether every attractor has a match within tol and the matches are a permutation. */
static void aim_flow_attractor_images(
    const aim_sym_group *grp, const aim_wfn *wfn, const aim_density_source *source, const aim_cp *cps,
    const int32_t *order, const int32_t *nucleus, int32_t n_att, double tol,
    int32_t *image, double *dev, uint8_t *valid)
{
    (void)wfn; (void)source;
    uint8_t *seen = (uint8_t *)calloc((size_t)n_att, sizeof(*seen));
    for (int32_t op = 0; op < grp->n_ops; ++op) {
        valid[op] = 1;
        dev[op] = 0.0;
        for (int32_t a = 0; a < n_att; ++a) {
            double target_xyz[3];
            aim_sym_apply_point(&grp->ops[op], grp->com, cps[order[a]].xyz, target_xyz);
            int32_t target_atom = -1;
            if (nucleus[a] >= 0) {
                if (!grp->ops[op].atom_perm || nucleus[a] >= grp->n_atoms) { valid[op] = 0; dev[op] = INFINITY; }
                else target_atom = grp->ops[op].atom_perm[nucleus[a]];
            }
            int32_t match = -1;
            double best_d = INFINITY;
            for (int32_t b = 0; b < n_att; ++b) {
                if ((nucleus[b] < 0) != (nucleus[a] < 0)) continue;
                if (nucleus[a] >= 0 && nucleus[b] != target_atom) continue;
                const double d = aim_flow_distance(cps[order[b]].xyz, target_xyz);
                if (d < best_d) { best_d = d; match = b; }
            }
            if (match < 0 || best_d > tol) valid[op] = 0;
            if (best_d > dev[op]) dev[op] = best_d;
            image[(size_t)op * (size_t)n_att + (size_t)a] = (match >= 0 && best_d <= tol) ? match : -1;
        }
        if (valid[op]) {
            memset(seen, 0, (size_t)(n_att > 0 ? n_att : 0) * sizeof(*seen)); /* a count the compiler cannot see to be positive at -O1 */
            for (int32_t a = 0; a < n_att; ++a) {
                const int32_t b = image[(size_t)op * (size_t)n_att + (size_t)a];
                if (b < 0 || b >= n_att || seen[b]) { valid[op] = 0; break; }
                seen[b] = 1;
            }
        }
    }
    free(seen);
}

static int32_t aim_flow_general_orbits(
    const aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_density_source *source,
    const aim_cp *cps,
    const int32_t *order,
    const int32_t *nucleus,
    int32_t n_attractors,
    int use_symmetry,
    aim_sym_group *grp_out,
    int32_t *representative,
    int32_t *operation_index,
    int32_t *n_unique_out,
    int *enabled_out)
{
    if (!cps || !order || !nucleus || n_attractors < 1 || !grp_out ||
        !representative || !operation_index || !n_unique_out || !enabled_out) {
        return AIM_ERR_ARG;
    }
    memset(grp_out, 0, sizeof(*grp_out));
    for (int32_t a = 0; a < n_attractors; ++a) {
        representative[a] = a;
        operation_index[a] = 0;
    }
    *n_unique_out = n_attractors;
    *enabled_out = 0;
    if (!use_symmetry) return AIM_OK;

    int32_t drc = source ? aim_sym_get_source(ctx, source, grp_out)
                         : (wfn ? aim_sym_get_wfn(ctx, wfn, grp_out) : AIM_ERR_ARG);
    if (drc != AIM_OK) return drc;
    if (grp_out->n_ops <= 1) return AIM_OK;

    /* An operation is used only if it takes the attractors onto the attractors (a nucleus onto the attractor of its
     * image nucleus), each within the site tolerance of the run. One that does not is dropped and the rest, closed to
     * a group, are used: a symmetry that holds for the density and the nuclei but not for one non-nuclear attractor
     * costs that operation, not the whole group, and the state records what was dropped. */
    const double site_tol = grp_out->site_tol > 0.0 ? grp_out->site_tol
                                                   : (grp_out->geom_tol > 0.0 ? 10.0 * grp_out->geom_tol : 1e-5);
    int32_t n_ops_found = grp_out->n_ops;
    int32_t *image = (int32_t *)malloc((size_t)n_ops_found * (size_t)n_attractors * sizeof(*image));
    double *dev = (double *)malloc((size_t)n_ops_found * sizeof(*dev));
    uint8_t *valid = (uint8_t *)malloc((size_t)n_ops_found * sizeof(*valid));
    if (!image || !dev || !valid) { free(image); free(dev); free(valid); return AIM_ERR_NOMEM; }
    aim_flow_attractor_images(grp_out, wfn, source, cps, order, nucleus, n_attractors, site_tol, image, dev, valid);
    int32_t n_valid = 0;
    for (int32_t op = 0; op < n_ops_found; ++op) n_valid += valid[op] ? 1 : 0;
    if (n_valid < n_ops_found) {
        double worst_dev = 0.0;
        for (int32_t op = 0; op < n_ops_found; ++op) if (!valid[op] && dev[op] > worst_dev) worst_dev = dev[op];
        uint8_t keep[AIM_SYM_MAX_OPS];
        memset(keep, 0, sizeof(keep));
        for (int32_t op = 0; op < n_ops_found; ++op) keep[op] = valid[op];
        keep[0] = 1;
        (void)aim_sym_keep_closure(grp_out, keep, dev);
        aim_sym_group sub;
        if (aim_sym_group_subset(grp_out, keep, &sub) != AIM_OK) {
            free(image); free(dev); free(valid);
            aim_sym_group_free(grp_out);
            return AIM_ERR_NOMEM;
        }
        const int32_t n_kept = sub.n_ops;
        aim_sym_state_note_site_closure(ctx, "flow attractors", n_ops_found, n_kept, worst_dev, site_tol);
        aim_sym_group_free(grp_out);
        *grp_out = sub;
        grp_out->site_tol = site_tol;
        free(image); free(dev); free(valid);
        if (grp_out->n_ops <= 1) {
            aim_sym_group_free(grp_out);
            return AIM_OK;
        }
        n_ops_found = grp_out->n_ops;
        image = (int32_t *)malloc((size_t)n_ops_found * (size_t)n_attractors * sizeof(*image));
        dev = (double *)malloc((size_t)n_ops_found * sizeof(*dev));
        valid = (uint8_t *)malloc((size_t)n_ops_found * sizeof(*valid));
        if (!image || !dev || !valid) { free(image); free(dev); free(valid); aim_sym_group_free(grp_out); return AIM_ERR_NOMEM; }
        aim_flow_attractor_images(grp_out, wfn, source, cps, order, nucleus, n_attractors, site_tol, image, dev, valid);
        for (int32_t op = 0; op < n_ops_found; ++op) {
            if (!valid[op]) { /* the kept operations were each valid: this cannot happen, and the identity alone is safe */
                free(image); free(dev); free(valid);
                aim_sym_group_free(grp_out);
                return AIM_OK;
            }
        }
    }
    free(dev);
    free(valid);

    const int32_t n_operations = grp_out->n_ops;

    int valid_all = 1;
    int32_t n_unique = 0;
    for (int32_t a = 0; a < n_attractors; ++a) {
        int32_t best = n_attractors;
        for (int32_t op = 0; op < n_operations; ++op) {
            const int32_t b = image[(size_t)op * (size_t)n_attractors + (size_t)a];
            if (b < best) best = b;
        }
        if (best >= n_attractors) { valid_all = 0; break; }
        representative[a] = best;
        operation_index[a] = -1;
        for (int32_t op = 0; op < n_operations; ++op) {
            if (image[(size_t)op * (size_t)n_attractors + (size_t)best] == a) {
                operation_index[a] = op;
                break;
            }
        }
        if (operation_index[a] < 0) { valid_all = 0; break; }
        if (best == a) ++n_unique;
    }
    if (valid_all) {
        *n_unique_out = n_unique;
        *enabled_out = 1;
    }
    free(image);
    if (!valid_all) {
        for (int32_t a = 0; a < n_attractors; ++a) {
            representative[a] = a;
            operation_index[a] = 0;
        }
        aim_sym_group_free(grp_out);
    }
    return AIM_OK;
}

/* The unit directions from attractor `a` towards the attractors near enough to share an interatomic surface with it (within
 * 1.8 of the nearest one), nearest first: the directions at which the flow's integrand is singular. */
static int32_t aim_flow_singular_directions(const aim_cp *cps, const int32_t *order, int32_t n_attractors, int32_t a,
                                              double *out, int32_t cap)
{
    double dmin = DBL_MAX;
    for (int32_t b = 0; b < n_attractors; ++b) {
        if (b == a) continue;
        const double d = aim_flow_distance(cps[order[a]].xyz, cps[order[b]].xyz);
        if (d < dmin) dmin = d;
    }
    double dist[64];
    int32_t n = 0;
    for (int32_t b = 0; b < n_attractors; ++b) {
        if (b == a) continue;
        double v[3] = {cps[order[b]].xyz[0] - cps[order[a]].xyz[0], cps[order[b]].xyz[1] - cps[order[a]].xyz[1],
                       cps[order[b]].xyz[2] - cps[order[a]].xyz[2]};
        const double d = sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
        if (!(d > 1e-9) || d > 1.8 * dmin) continue;
        int32_t pos = n < cap ? n : cap - 1;
        if (n >= cap && d >= dist[cap - 1]) continue;
        while (pos > 0 && dist[pos - 1] > d) {
            dist[pos] = dist[pos - 1];
            out[3 * pos + 0] = out[3 * (pos - 1) + 0];
            out[3 * pos + 1] = out[3 * (pos - 1) + 1];
            out[3 * pos + 2] = out[3 * (pos - 1) + 2];
            --pos;
        }
        dist[pos] = d;
        out[3 * pos + 0] = v[0] / d; out[3 * pos + 1] = v[1] / d; out[3 * pos + 2] = v[2] / d;
        if (n < cap) ++n;
    }
    return n;
}

/* The operations of the group that fix an attractor (the identity first): its stabilizer, within the site tolerance and, for
 * a nuclear attractor, with the nucleus mapped onto itself. */
static int32_t aim_flow_attractor_stabilizer(const aim_sym_group *grp, const double p[3], int32_t nucleus, int32_t *out)
{
    const double tol = grp->site_tol > 0.0 ? grp->site_tol : (grp->geom_tol > 0.0 ? 10.0 * grp->geom_tol : 1e-5);
    int32_t n = 0;
    for (int32_t op = 0; op < grp->n_ops && n < AIM_SYM_MAX_OPS; ++op) {
        double q[3];
        aim_sym_apply_point(&grp->ops[op], grp->com, p, q);
        if (aim_flow_distance(q, p) > tol) continue;
        if (nucleus >= 0 && grp->ops[op].atom_perm && nucleus < grp->n_atoms && grp->ops[op].atom_perm[nucleus] != nucleus) continue;
        out[n++] = op;
    }
    return n;
}

static void aim_flow_project_result(
    const aim_wfn *wfn, const aim_density_source *density_src, const aim_cp *cps, const int32_t *order,
    const int32_t *nucleus, const aim_sym_op *op, int32_t target,
    const aim_basin_flow_result *src_res, aim_basin_flow_result *dst_res)
{
    *dst_res = *src_res;
    dst_res->attractor_index = target;
    dst_res->atom_index = nucleus[target];
    dst_res->n_failed_streams = 0;
    dst_res->n_streams = 0;
    dst_res->n_flow_steps = 0;
    dst_res->n_angular_patches = 0;
    dst_res->nuclear_charge = (!density_src && nucleus[target] >= 0) ? wfn->atomic_Z[nucleus[target]]
                                                                     : (density_src ? NAN : 0.0);
    memcpy(dst_res->attractor_xyz, cps[order[target]].xyz, sizeof(dst_res->attractor_xyz));
    if (nucleus[target] >= 0) {
        const double *orig = density_src ? &density_src->center_xyz[3 * (size_t)nucleus[target]]
                                         : &wfn->atom_xyz[3 * (size_t)nucleus[target]];
        memcpy(dst_res->moment_origin_xyz, orig, sizeof(dst_res->moment_origin_xyz));
    } else {
        memcpy(dst_res->moment_origin_xyz, cps[order[target]].xyz, sizeof(dst_res->moment_origin_xyz));
    }
    aim_sym_apply_vec(op, src_res->dipole, dst_res->dipole);
    for (int i = 0; i < 3; ++i) {
        double e_tot = 0.0, e_ang = 0.0, e_rad = 0.0;
        for (int j = 0; j < 3; ++j) {
            double c = fabs(op->R[3 * i + j]);
            e_tot += c * src_res->estimated_error[1 + j];
            e_ang += c * src_res->estimated_angular_error[1 + j];
            e_rad += c * src_res->estimated_radial_error[1 + j];
        }
        dst_res->estimated_error[1 + i] = e_tot;
        dst_res->estimated_angular_error[1 + i] = e_ang;
        dst_res->estimated_radial_error[1 + i] = e_rad;
    }
    dst_res->q = dst_res->nuclear_charge - dst_res->N;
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
    aim_flow_state state = {wfn, source, NULL, NULL, NULL, center, scratch, NULL, 0, NULL};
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
            double xyz[3], rho = 0.0, outward = 0.0;
            for (int32_t k = 0; k < 3; ++k) xyz[k] = center[k] + *beta * normal[k];
            if (!aim_flow_outward_speed(&state, xyz, normal, &outward, &rho)) outward = -1.0;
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

/* The attractor whose capture ball the steepest ascent from x0 enters, or -1. One unit-speed adaptive step at a time,
 * the same stepper that traces bond paths; the ascent is abandoned where it stalls or after a long path. */
static int32_t aim_flow_ascend_to_capture(
    const aim_density_source *source, double *scratch, const double x0[3],
    int32_t n_attractors, const double *attractor_xyz, const double *capture)
{
    double cur[3] = {x0[0], x0[1], x0[2]}, next[3];
    double step = 0.01;
    int32_t rejections = 0;
    for (int32_t it = 0; it < 200000; ++it) {
        double dmin = DBL_MAX;
        int32_t nearest = -1;
        for (int32_t a = 0; a < n_attractors; ++a) {
            const double d = aim_flow_distance(cur, &attractor_xyz[3 * (size_t)a]);
            if (d < dmin) { dmin = d; nearest = a; }
        }
        if (nearest >= 0 && dmin <= capture[nearest]) return nearest;
        const double h_max = fmin(0.1, fmax(0.004, 0.35 * dmin));
        double accepted = 0.0;
        const int32_t rc = aim_topology_flow_advance(source, scratch, cur, 1, h_max, &step, &rejections, next, &accepted);
        if (rc != AIM_OK || !(accepted > 0.0)) return -1;
        memcpy(cur, next, sizeof(cur));
    }
    return -1;
}

AIM_INTERNAL int32_t aim_flow_nucleus_hosts(
    const aim_density_source *source, int32_t n_attractors, const double *attractor_xyz,
    int32_t n_centers, const double *center_xyz, const int32_t *owns_basin, int32_t *host_out)
{
    if (!source || !source->eval || !host_out || n_centers < 0 || (n_centers > 0 && (!center_xyz || !owns_basin)) ||
        n_attractors < 0 || (n_attractors > 0 && !attractor_xyz)) return AIM_ERR_ARG;
    for (int32_t a = 0; a < n_centers; ++a) host_out[a] = owns_basin[a] ? -2 : -1;
    if (n_attractors < 1) return AIM_OK;
    const size_t n_scratch = (size_t)(source->n_scratch > 0 ? source->n_scratch : 1);
    double *scratch = (double *)calloc(n_scratch, sizeof(double));
    double *capture = (double *)malloc((size_t)n_attractors * sizeof(double));
    if (!scratch || !capture) { free(scratch); free(capture); return AIM_ERR_NOMEM; }
    for (int32_t a = 0; a < n_attractors; ++a) {
        double nearest_other = DBL_MAX;
        for (int32_t b = 0; b < n_attractors; ++b) {
            if (b == a) continue;
            const double d = aim_flow_distance(&attractor_xyz[3 * (size_t)a], &attractor_xyz[3 * (size_t)b]);
            if (d < nearest_other) nearest_other = d;
        }
        capture[a] = fmin(0.05, 0.25 * nearest_other);
    }
    static const double axes[6][3] = {{1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1}};
    const double displacement = 1e-3;
    for (int32_t a = 0; a < n_centers; ++a) {
        if (owns_basin[a]) continue;
        const double *r = &center_xyz[3 * (size_t)a];
        const int32_t first = aim_flow_ascend_to_capture(source, scratch, r, n_attractors, attractor_xyz, capture);
        int32_t host = first;
        for (int k = 0; k < 6 && host >= 0; ++k) {
            const double p[3] = {r[0] + displacement * axes[k][0], r[1] + displacement * axes[k][1],
                                 r[2] + displacement * axes[k][2]};
            if (aim_flow_ascend_to_capture(source, scratch, p, n_attractors, attractor_xyz, capture) != first)
                host = -1;
        }
        host_out[a] = host;
    }
    free(scratch);
    free(capture);
    return AIM_OK;
}

/* The nucleus that owns the attractor at xyz: the nearest nucleus of positive charge within 0.3 bohr, or -1. */
static int32_t aim_flow_owner_of_attractor(int32_t n_centers, const double *center_xyz, const double *center_Z,
                                           const double xyz[3])
{
    double best2 = 0.3 * 0.3;
    int32_t best = -1;
    for (int32_t a = 0; a < n_centers; ++a) {
        if (!(center_Z[a] > 0.0)) continue;
        const double dx = xyz[0] - center_xyz[3 * (size_t)a];
        const double dy = xyz[1] - center_xyz[3 * (size_t)a + 1];
        const double dz = xyz[2] - center_xyz[3 * (size_t)a + 2];
        const double d2 = dx * dx + dy * dy + dz * dz;
        if (d2 < best2) { best2 = d2; best = a; }
    }
    return best;
}

AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_flow_nuclear_hosts(
    const aim_density_source *source, int32_t n_attractors, const double *attractor_xyz,
    int32_t n_centers, const double *center_xyz, const double *center_Z, int32_t *host_nucleus_out)
{
    if (!source || !host_nucleus_out || n_centers < 0 || (n_centers > 0 && (!center_xyz || !center_Z)) ||
        n_attractors < 0 || (n_attractors > 0 && !attractor_xyz)) return AIM_ERR_ARG;
    int32_t *owner = (int32_t *)malloc((size_t)(n_attractors > 0 ? n_attractors : 1) * sizeof(int32_t));
    int32_t *owns = (int32_t *)calloc((size_t)(n_centers > 0 ? n_centers : 1), sizeof(int32_t));
    int32_t *host = (int32_t *)malloc((size_t)(n_centers > 0 ? n_centers : 1) * sizeof(int32_t));
    if (!owner || !owns || !host) { free(owner); free(owns); free(host); return AIM_ERR_NOMEM; }
    /* a centre of either sign without an attractor of its own is held (an external point charge may be negative);
     * only a ghost, which has no charge, keeps its own row */
    for (int32_t a = 0; a < n_centers; ++a) owns[a] = !(fabs(center_Z[a]) > 0.0);
    for (int32_t k = 0; k < n_attractors; ++k) {
        owner[k] = aim_flow_owner_of_attractor(n_centers, center_xyz, center_Z, &attractor_xyz[3 * (size_t)k]);
        if (owner[k] >= 0) owns[owner[k]] = 1;
    }
    const int32_t rc = aim_flow_nucleus_hosts(source, n_attractors, attractor_xyz, n_centers, center_xyz, owns, host);
    if (rc == AIM_OK) {
        for (int32_t a = 0; a < n_centers; ++a) {
            if (owns[a]) host_nucleus_out[a] = -2;
            else host_nucleus_out[a] = (host[a] >= 0) ? owner[host[a]] : -1;
        }
    }
    free(owner); free(owns); free(host);
    return rc;
}

AIM_INTERNAL AIM_MAYBE_UNUSED void aim_k3_empty_nucleus_row(int32_t atom, double Z, const double xyz[3], int32_t has_bie,
                                           aim_atom_result *row)
{
    memset(row, 0, sizeof(*row));
    row->atom_index = atom;
    row->nuclear_charge = Z;
    row->q = Z;
    memcpy(row->center, xyz, 3 * sizeof(double));
    row->volume = 0.0;
    row->reserved_energy = NAN;
    row->lambda_loc = NAN;
    row->V_BIE = has_bie ? 0.0 : NAN;
    row->E_BIE = has_bie ? 0.0 : NAN;
}

AIM_INTERNAL AIM_MAYBE_UNUSED void aim_k3_hold_nucleus_rows(
    int32_t n_centers, const double *center_Z, const int32_t *host_nucleus, int32_t n_rows, aim_atom_result *rows)
{
    if (n_centers <= 0 || !center_Z || !host_nucleus || n_rows <= 0 || !rows) return;
    int32_t *row_of = (int32_t *)malloc((size_t)n_centers * sizeof(int32_t));
    if (!row_of) return;
    for (int32_t a = 0; a < n_centers; ++a) row_of[a] = -1;
    for (int32_t i = 0; i < n_rows; ++i) {
        const int32_t a = rows[i].atom_index;
        if (a >= 0 && a < n_centers && row_of[a] < 0) row_of[a] = i;
    }
    uint8_t *received = (uint8_t *)calloc((size_t)n_rows, sizeof(uint8_t));
    if (!received) { free(row_of); return; }
    for (int32_t a = 0; a < n_centers; ++a) {
        if (host_nucleus[a] == -2) continue;
        const int32_t i = row_of[a];
        const int32_t h = host_nucleus[a];
        const int32_t j = (h >= 0 && h < n_centers) ? row_of[h] : -1;
        if (j < 0 || j == i) {
            /* on a zero-flux surface, or held by a basin that is not among the rows: reported, not assigned */
            if (i >= 0) rows[i].host_basin = -1;
            continue;
        }
        aim_atom_result *host = &rows[j];
        host->nuclear_charge += center_Z[a];
        received[j] = 1;
        if (i < 0) continue;
        /* what the integration found in the ball around the nucleus is the host's: all of it moves, and the row of
         * the nucleus keeps only the nucleus */
        aim_atom_result *held = &rows[i];
        for (int q = 0; q < 3; ++q)
            host->dipole[q] += held->dipole[q] + held->N * (held->center[q] - host->center[q]);
        host->N += held->N;
        if (isfinite(held->volume)) host->volume = isfinite(host->volume) ? host->volume + held->volume : held->volume;
        if (isfinite(held->G)) host->G += held->G;
        if (isfinite(held->K)) host->K += held->K;
        if (isfinite(held->L)) host->L += held->L;
        if (isfinite(held->V_BIE)) host->V_BIE += held->V_BIE;
        if (isfinite(held->E_BIE)) host->E_BIE += held->E_BIE;
        held->N = 0.0;
        held->q = 0.0;
        held->nuclear_charge = 0.0;
        held->dipole[0] = held->dipole[1] = held->dipole[2] = 0.0;
        if (isfinite(held->volume)) held->volume = 0.0;
        if (isfinite(held->G)) held->G = 0.0;
        if (isfinite(held->K)) held->K = 0.0;
        if (isfinite(held->L)) held->L = 0.0;
        if (isfinite(held->V_BIE)) held->V_BIE = 0.0;
        if (isfinite(held->E_BIE)) held->E_BIE = 0.0;
        held->host_basin = j + 1;
    }
    for (int32_t j = 0; j < n_rows; ++j)
        if (received[j]) rows[j].q = rows[j].nuclear_charge - rows[j].N;
    free(received);
    free(row_of);
}

AIM_INTERNAL int32_t aim_flow_center_for_attractor(const aim_density_source *source, const double xyz[3])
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
    /* Block mode (the Becke partition): the samples of block k, in item order, wait in blocks[k] whichever thread made them,
     * and are delivered in block order, so that the sink sees the same sequence for every number of threads and every
     * schedule. cur_block[t] is the block that thread t is working on. */
    size_t n_blocks;
    aim_flow_sink_buf_bucket *blocks;
    int64_t *cur_block;
} aim_flow_sink_buf;

static int32_t aim_flow_sink_buf_reserve(aim_flow_sink_buf_bucket *bk, size_t need)
{
    if (need <= bk->cap) return AIM_OK;
    size_t next = bk->cap > 0u ? bk->cap : 4096u;
    while (next < need) {
        if (next > SIZE_MAX / 2u) return AIM_ERR_NOMEM;
        next *= 2u;
    }
    if (next > SIZE_MAX / (3u * sizeof(double))) return AIM_ERR_RANGE;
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
    if (sb->blocks && sb->cur_block && sb->cur_block[ut] >= 0 && (size_t)sb->cur_block[ut] < sb->n_blocks) {
        bk = &sb->blocks[(size_t)sb->cur_block[ut]];
    }
    if ((uint64_t)n_pts > SIZE_MAX - bk->len) return AIM_ERR_RANGE;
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
    for (size_t blk = 0; sb->blocks && blk < sb->n_blocks; ++blk) {
        const aim_flow_sink_buf_bucket *bk = &sb->blocks[blk];
        size_t pos = 0u;
        while (pos < bk->len) {
            const int32_t b0 = bk->basin[pos];
            const int32_t a0 = bk->atom[pos];
            size_t end = pos + 1u;
            while (end < bk->len && bk->basin[end] == b0 && bk->atom[end] == a0) ++end;
            const int32_t rc = sink(b0, a0, 0, (aim_int)(end - pos), &bk->xyz[3u * pos], &bk->wts[pos], sink_user);
            if (rc != AIM_OK) return rc;
            pos = end;
        }
    }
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

static void aim_flow_sink_buf_clear(aim_flow_sink_buf *sb)
{
    if (!sb || !sb->buckets) return;
    for (int32_t t = 0; t < sb->n_threads; ++t) sb->buckets[t].len = 0u;
    for (size_t k = 0; sb->blocks && k < sb->n_blocks; ++k) sb->blocks[k].len = 0u;
}

static void aim_flow_sink_buf_blocks_free(aim_flow_sink_buf *sb)
{
    if (!sb) return;
    for (size_t k = 0; sb->blocks && k < sb->n_blocks; ++k) {
        free(sb->blocks[k].xyz);
        free(sb->blocks[k].wts);
        free(sb->blocks[k].basin);
        free(sb->blocks[k].atom);
    }
    free(sb->blocks);
    free(sb->cur_block);
    sb->blocks = NULL;
    sb->cur_block = NULL;
    sb->n_blocks = 0u;
}

/* Block mode for n_blocks blocks: empty buckets, and no thread working on any block yet */
static int32_t aim_flow_sink_buf_blocks_prepare(aim_flow_sink_buf *sb, size_t n_blocks)
{
    if (!sb || !sb->buckets || sb->n_threads < 1) return AIM_ERR_ARG;
    aim_flow_sink_buf_blocks_free(sb);
    sb->blocks = (aim_flow_sink_buf_bucket *)calloc(n_blocks > 0u ? n_blocks : 1u, sizeof(*sb->blocks));
    sb->cur_block = (int64_t *)malloc((size_t)sb->n_threads * sizeof(int64_t));
    if (!sb->blocks || !sb->cur_block) {
        aim_flow_sink_buf_blocks_free(sb);
        return AIM_ERR_NOMEM;
    }
    for (int32_t t = 0; t < sb->n_threads; ++t) sb->cur_block[t] = -1;
    sb->n_blocks = n_blocks;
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
    const aim_sym_op *op)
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
        if (add_n > SIZE_MAX - orig_len) return AIM_ERR_RANGE;
        const int32_t rrc = aim_flow_sink_buf_reserve(bk, orig_len + add_n);
        if (rrc != AIM_OK) return rrc;
        size_t w = orig_len;
        for (size_t i = 0u; i < orig_len; ++i) {
            if (bk->basin[i] != rep_basin) continue;
            aim_sym_apply_point(op, sym_center, &bk->xyz[3u * i], &bk->xyz[3u * w]);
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
    aim_flow_sink_buf_blocks_free(sb);
    for (int32_t t = 0; t < sb->n_threads; ++t) {
        free(sb->buckets[t].xyz);
        free(sb->buckets[t].wts);
        free(sb->buckets[t].basin);
        free(sb->buckets[t].atom);
    }
    free(sb->buckets);
    sb->buckets = NULL;
}

/* A zero-flux basin has integral Laplacian(rho) = 0 by the divergence theorem,
 * for a scalar density and for the time component of a four-current alike. */
enum { AIM_BECKE_FLUX = AIM_FLOW_BASE_PROPERTIES, AIM_BECKE_FLUX_NORM, AIM_BECKE_PROPERTIES,
       AIM_BECKE_PANEL_NODES = 15 };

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
    const double *cap_radius;
    const double *pts_xyz;
    const double *pts_w;
    size_t n_pts;
    double cutoff;
    double rho_floor;
    int32_t check_flux;
    int32_t emit_samples;
    aim_flow_sample_sink_fn sample_sink;
    void *sample_user;
    int32_t n_threads;
    const int32_t *pts_rep_idx;
    int32_t use_sym;
    double sym_com[3];
    const aim_sym_op *sym_ops;
    int32_t n_sym_ops;
    const int32_t *att_perm;
    const int32_t *rep_mult;
    const int32_t *rep_off;
    const int32_t *rep_coset_ops;
    double *blk_val;        /* the sums of each block of consecutive work items: n_blocks x n_attractors x AIM_BECKE_PROPERTIES */
    size_t block_size;      /* work items per block: a function of the number of items alone */
    int64_t *block_tag;     /* per thread: the block it works on, for a sink that takes the samples in block order; may be NULL */
    int64_t *thr_pts;
    int64_t *thr_steps;
    int64_t *thr_failed;
    int32_t *thr_status;
} aim_flow_becke_job;

typedef struct aim_flow_becke_ray_job {
    aim_flow_becke_job base;
    int32_t n_mc;
    int32_t n_rep_mc;
    size_t n_rays;
    const int32_t *rep_mc_sites;
    const double *mc_xyz;
    const double *rab;
    const double *aij;
    int32_t has_micro;
    int32_t n_micro;
    const double *micro_xyz;
    int32_t n_panels;
    int32_t nang;
    int32_t rotate;
    const double *ang_d3;
    const double *ang_w;
    /* the directions of each representative's cell: the Lebedev rule of the sphere, or the rule of the wedge of its stabilizer;
     * the rays of a representative are consecutive, from ray_start[rep] */
    const int32_t *rep_ang_n;
    const double * const *rep_ang_d3;
    const double * const *rep_ang_w;
    const uint8_t *rep_ang_rotate;           /* the fixed rotation of the second rule applies: the rule is the Lebedev rule */
    const size_t *ray_start;
    double gl_x[AIM_BECKE_PANEL_NODES];
    double gl_w[AIM_BECKE_PANEL_NODES];
} aim_flow_becke_ray_job;

static int32_t aim_flow_becke_eval_rg(
    const aim_wfn *wfn, const aim_density_source *source, const double xyz[3],
    double *scratch, double *rho_out, double grad_out[3])
{
    double rho = NAN;
    if (source) {
        if (source->eval(source->user, xyz, 1, scratch, &rho, grad_out, NULL) != AIM_OK) return 0;
    } else {
        aim_eval_density_point_buf(wfn, xyz, 1, scratch, &rho, grad_out, NULL, NULL, NULL, NULL);
    }
    *rho_out = rho;
    return isfinite(rho) && isfinite(grad_out[0]) && isfinite(grad_out[1]) && isfinite(grad_out[2]);
}

typedef struct aim_flow_becke_jet_ctx {
    const aim_wfn *wfn;
    const aim_density_source *source;
    double *scratch;
} aim_flow_becke_jet_ctx;

static int32_t aim_flow_becke_jet_cb(
    void *user, const double xyz[3], int32_t order,
    double *val_out, double grad_out[3], double hess_out[9])
{
    const aim_flow_becke_jet_ctx *jc = (const aim_flow_becke_jet_ctx *)user;
    double rho = NAN;
    if (jc->source) {
        const int32_t rc = jc->source->eval(
            jc->source->user, xyz, order, jc->scratch, &rho, grad_out, hess_out);
        if (rc != AIM_OK) return rc < 0 ? rc : AIM_ERR_CONVERGE;
    } else {
        aim_eval_density_point_buf(jc->wfn, xyz, order, jc->scratch, &rho, grad_out, hess_out, NULL, NULL, NULL);
    }
    *val_out = rho;
    return (isfinite(rho) && rho > 0.0) ? AIM_OK : AIM_ERR_CONVERGE;
}

static int32_t aim_flow_becke_classify_point(
    const aim_flow_becke_job *job, const double pt[3], double rho, const double g[3],
    double *scratch, int32_t *steps_out)
{
    const int32_t nb = job->n_attractors;
    int32_t basin = -1;
    int32_t steps = 0;
    if (nb == 1) {
        *steps_out = 0;
        return 0;
    }
    double min_d2 = DBL_MAX;
    int32_t best_a = 0;
    for (int32_t a = 0; a < nb; ++a) {
        const double *att = job->basins[a].attractor_xyz;
        const double dx = pt[0] - att[0], dy = pt[1] - att[1], dz = pt[2] - att[2];
        const double d2 = dx * dx + dy * dy + dz * dz;
        const double cap_r = job->cap_radius ? job->cap_radius[a] : fmin(job->basins[a].beta_radius, 0.55);
        int captured = (d2 <= cap_r * cap_r);
        if (!captured && job->trap_radius && job->trap_radius[a] > 0.0) {
            const double *tc = &job->trap_center_xyz[3 * (size_t)a];
            const double tx = pt[0] - tc[0], ty = pt[1] - tc[1], tz = pt[2] - tc[2];
            if (tx * tx + ty * ty + tz * tz <= job->trap_radius[a] * job->trap_radius[a]) {
                captured = 1;
            }
        }
        if (captured) {
            *steps_out = 0;
            return a;
        }
        if (d2 < min_d2) { min_d2 = d2; best_a = a; }
    }
    if (rho <= job->cutoff) {
        *steps_out = 0;
        return best_a;
    }
    double x[3] = {pt[0], pt[1], pt[2]};
    double r_cur = rho;
    double g_cur[3] = {g[0], g[1], g[2]};
    double gn_cur = hypot(hypot(g_cur[0], g_cur[1]), g_cur[2]);
    if (!(gn_cur > 1e-11) || !isfinite(gn_cur)) {
        *steps_out = steps;
        return best_a;
    }
    aim_flow_becke_jet_ctx jctx = {job->wfn, job->source, scratch};
    const aim_ode3_problem prob = {aim_flow_becke_jet_cb, NULL, &jctx, +1, 1e-13};
    double u_cur[3] = {g_cur[0] / gn_cur, g_cur[1] / gn_cur, g_cur[2] / gn_cur};
    double h_cur = fmax(1e-4, fmin(0.45, 0.45 * sqrt(min_d2)));
    int32_t explicit_rejections = 0;
    int32_t rodas_steps_left = 0;
    int32_t rodas_count = 0;
    for (int32_t it = 0; it < 4096; ++it) {
        min_d2 = DBL_MAX;
        best_a = 0;
        for (int32_t a = 0; a < nb; ++a) {
            const double *att = job->basins[a].attractor_xyz;
            const double dx = x[0] - att[0], dy = x[1] - att[1], dz = x[2] - att[2];
            const double d2 = dx * dx + dy * dy + dz * dz;
            const double cap_r = job->cap_radius ? job->cap_radius[a] : fmin(job->basins[a].beta_radius, 0.55);
            int captured = (d2 <= cap_r * cap_r);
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
        if (!(gn_cur > 1e-11) || !isfinite(gn_cur)) {
            basin = best_a;
            break;
        }
        const double dist_near = sqrt(min_d2);
        const aim_ode3_ctrl ctrl = {
            (it < 2) ? 2.5e-4 : 7.5e-4,
            1.0,
            (it < 2) ? 0.55 : 0.85,
            1e-6,
            fmax(1e-6, fmin(1.25, 0.45 * dist_near)),
            0.0,
            1e-12,
            8.0,
            5,
            2,
            0,
            1,
            1
        };
        const int32_t rc = aim_ode3_advance(
            &prob, &ctrl, x, x, &r_cur, g_cur, &gn_cur, u_cur,
            &h_cur, &explicit_rejections, &rodas_steps_left, &rodas_count, &steps, NULL, NULL);
        if (rc != AIM_OK) {
            const double b_lim = fmin(2.0 * job->basins[best_a].beta_radius, 0.95);
            if (gn_cur <= 5e-5 || min_d2 <= b_lim * b_lim ||
                (job->rho_floor > 0.0 && r_cur <= job->rho_floor)) {
                basin = best_a;
            }
            break;
        }
    }
    if (basin < 0) {
        const double b_lim = fmin(2.0 * job->basins[best_a].beta_radius, 0.95);
        if (gn_cur <= 5e-5 || min_d2 <= b_lim * b_lim ||
            (job->rho_floor > 0.0 && r_cur <= job->rho_floor)) {
            basin = best_a;
        }
    }
    *steps_out = steps;
    return basin;
}

static int32_t aim_flow_becke_accumulate(
    aim_flow_becke_job *job, int32_t utid, int32_t need_kin,
    int32_t rep_idx, int32_t basin, const double pt[3], double w, double rho, double lap,
    double G, double K, int32_t steps,
    double *val, int64_t *pts_cnt, int64_t *steps_acc,
    double *buf_xyz, double *buf_wts, int32_t *buf_cnt)
{
    const int32_t n_fold = (job->use_sym && job->rep_mult) ? job->rep_mult[rep_idx] : 1;
    const int32_t off = (job->use_sym && job->rep_off) ? job->rep_off[rep_idx] : 0;
    for (int32_t m = 0; m < n_fold; ++m) {
        const int32_t op = (job->use_sym && job->rep_coset_ops) ? job->rep_coset_ops[off + m] : 0;
        const int32_t b_m = (job->use_sym && op > 0 && job->att_perm)
            ? job->att_perm[(size_t)op * (size_t)job->n_attractors + (size_t)basin] : basin;
        if (b_m < 0 || b_m >= job->n_attractors) continue;
        double pt_m[3];
        if (op > 0 && job->use_sym && job->sym_ops) {
            aim_sym_apply_point(&job->sym_ops[op], job->sym_com, pt, pt_m);
        } else {
            pt_m[0] = pt[0]; pt_m[1] = pt[1]; pt_m[2] = pt[2];
        }
        double *bv = &val[(size_t)b_m * (size_t)AIM_BECKE_PROPERTIES];
        const double *orig = job->basins[b_m].moment_origin_xyz;
        bv[0] += w * rho;
        bv[1] += -w * (pt_m[0] - orig[0]) * rho;
        bv[2] += -w * (pt_m[1] - orig[1]) * rho;
        bv[3] += -w * (pt_m[2] - orig[2]) * rho;
        if (need_kin) {
            bv[4] += w * G;
            bv[5] += w * K;
        }
        bv[AIM_BECKE_FLUX] += w * lap;
        bv[AIM_BECKE_FLUX_NORM] += fabs(w * lap);
        ++pts_cnt[b_m];
        steps_acc[b_m] += (int64_t)steps;

        if (job->emit_samples) {
            int32_t c = buf_cnt[b_m];
            double *px = &buf_xyz[((size_t)b_m * AIM_BECKE_BATCH + (size_t)c) * 3u];
            px[0] = pt_m[0]; px[1] = pt_m[1]; px[2] = pt_m[2];
            buf_wts[(size_t)b_m * AIM_BECKE_BATCH + (size_t)c] = w;
            buf_cnt[b_m] = ++c;
            if (c == AIM_BECKE_BATCH) {
                const int32_t s_rc = job->sample_sink(
                    b_m, job->basins[b_m].atom_index, utid, (aim_int)c,
                    &buf_xyz[(size_t)b_m * AIM_BECKE_BATCH * 3u],
                    &buf_wts[(size_t)b_m * AIM_BECKE_BATCH], job->sample_user);
                if (s_rc != AIM_OK) {
                    job->thr_status[utid] = s_rc;
                    return s_rc;
                }
                buf_cnt[b_m] = 0;
            }
        }
    }
    return AIM_OK;
}

static void aim_flow_becke_flush_samples(
    aim_flow_becke_job *job, int32_t utid,
    const double *buf_xyz, const double *buf_wts, int32_t *buf_cnt)
{
    if (!job->emit_samples) return;
    const int32_t nb = job->n_attractors;
    for (int32_t b = 0; b < nb && job->thr_status[utid] == AIM_OK; ++b) {
        if (buf_cnt[b] > 0) {
            job->thr_status[utid] = job->sample_sink(
                b, job->basins[b].atom_index, utid, (aim_int)buf_cnt[b],
                &buf_xyz[(size_t)b * AIM_BECKE_BATCH * 3u],
                &buf_wts[(size_t)b * AIM_BECKE_BATCH], job->sample_user);
            buf_cnt[b] = 0;
        }
    }
}

static double aim_flow_becke_weight(
    int32_t n_mc, const double *mc_xyz, const double *rab, const double *aij, int32_t a,
    const double pt[3], double *dist, double *pw)
{
    if (n_mc == 1) return 1.0;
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
            if (nu < -1.0) nu = -1.0;
            else if (nu > 1.0) nu = 1.0;
            if (aij) {
                const double a_val = aij[(size_t)i * (size_t)n_mc + (size_t)j];
                if (a_val != 0.0) nu += a_val * (1.0 - nu * nu);
            }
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
    return (sum_pw > 0.0) ? (pw[a] / sum_pw) : 0.0;
}

/* The partition sums its work items (grid points, rays) over fixed blocks of consecutive items, whatever the number of
 * threads: block k holds the sums of the items [k b, (k + 1) b) taken in item order, and the blocks are added in block
 * order, so the result is the same, bit for bit, for every number of threads and every schedule (a sum per thread would
 * add the items in the order that the schedule gave each thread). b is a function of the number of items alone. */
enum { AIM_BECKE_MAX_BLOCKS = 4096 };

static size_t aim_flow_becke_block_size(size_t n_items)
{
    return n_items < (size_t)AIM_BECKE_MAX_BLOCKS ? 1u : (n_items + (size_t)AIM_BECKE_MAX_BLOCKS - 1u) / (size_t)AIM_BECKE_MAX_BLOCKS;
}

static size_t aim_flow_becke_block_count(size_t n_items, size_t block_size)
{
    return block_size > 0u ? (n_items + block_size - 1u) / block_size : 0u;
}

/* out += the sum over the blocks, in block order, of each (attractor, property) */
static void aim_flow_becke_reduce_blocks(const double *blk_val, size_t n_blocks, int32_t n_attractors, double *out)
{
    const size_t stride = (size_t)n_attractors * (size_t)AIM_BECKE_PROPERTIES;
    for (size_t k = 0; k < stride; ++k) {
        double sum = 0.0;
        for (size_t blk = 0; blk < n_blocks; ++blk) sum += blk_val[blk * stride + k];
        out[k] += sum;
    }
}

static void aim_flow_becke_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    aim_flow_becke_job *job = (aim_flow_becke_job *)arg;
    const int32_t nb = job->n_attractors;
    const int32_t utid = (tid >= 0 && tid < job->n_threads) ? tid : 0;
    if (job->thr_status[utid] != AIM_OK) return;
    const size_t scratch_elems = job->source
        ? (job->source->n_scratch > 0 ? (size_t)job->source->n_scratch : 1u)
        : ((size_t)job->wfn->nao > 0 && (size_t)job->wfn->nao <= SIZE_MAX / (10u * sizeof(double))
               ? 10u * (size_t)job->wfn->nao : 0u);
    if (scratch_elems == 0u || scratch_elems > SIZE_MAX / sizeof(double)) {
        job->thr_status[utid] = AIM_ERR_RANGE;
        return;
    }
    double *scratch = (double *)malloc(scratch_elems * sizeof(double));
    double *kinetic_scratch = NULL;
    if (job->kinetic_eval) {
        const size_t k_elems = job->kinetic_n_scratch > 0 ? (size_t)job->kinetic_n_scratch : 1u;
        kinetic_scratch = (double *)malloc(k_elems * sizeof(double));
    }
    double *buf_xyz = job->emit_samples
        ? (double *)malloc((size_t)nb * AIM_BECKE_BATCH * 3u * sizeof(double)) : NULL;
    double *buf_wts = job->emit_samples
        ? (double *)malloc((size_t)nb * AIM_BECKE_BATCH * sizeof(double)) : NULL;
    int32_t *buf_cnt = job->emit_samples
        ? (int32_t *)calloc((size_t)nb, sizeof(int32_t)) : NULL;
    if (!scratch || (job->kinetic_eval && !kinetic_scratch) ||
        (job->emit_samples && (!buf_xyz || !buf_wts || !buf_cnt))) {
        free(scratch); free(kinetic_scratch); free(buf_xyz); free(buf_wts); free(buf_cnt);
        job->thr_status[utid] = AIM_ERR_NOMEM;
        return;
    }
    aim_flow_state state = {
        job->wfn, job->source, job->kinetic_eval, job->kinetic_user, kinetic_scratch,
        NULL, scratch, NULL, 0, NULL
    };
    const int32_t need_kin = (!job->source || job->kinetic_eval) ? 1 : 0;
    int64_t *pts_cnt = &job->thr_pts[(size_t)utid * (size_t)nb];
    int64_t *steps_acc = &job->thr_steps[(size_t)utid * (size_t)nb];
    int64_t failed_local = 0;
    int stop = 0;

    for (aim_int blk = begin; blk < end && !stop; ++blk) {
    double *val = &job->blk_val[(size_t)blk * (size_t)nb * (size_t)AIM_BECKE_PROPERTIES];
    const size_t blk_lo = (size_t)blk * job->block_size;
    const size_t blk_hi = (blk_lo + job->block_size < job->n_pts) ? blk_lo + job->block_size : job->n_pts;
    if (job->block_tag) job->block_tag[utid] = (int64_t)blk;
    for (size_t idx = blk_lo; idx < blk_hi; ++idx) {
        const double *pt = &job->pts_xyz[3u * idx];
        const double w = job->pts_w[idx];
        if (aim_flow_node_outside_cell(job->source, pt)) continue;
        double rho = 0.0, g[3] = {0.0, 0.0, 0.0}, G = 0.0, K = 0.0, lap = 0.0;
        aim_flow_fields(&state, pt, &rho, (nb > 1) ? g : NULL, NULL, job->check_flux ? &lap : NULL,
                        need_kin ? &G : NULL, need_kin ? &K : NULL);
        if (!isfinite(rho) || !isfinite(lap) || !isfinite(g[0]) || !isfinite(g[1]) || !isfinite(g[2]) ||
            (need_kin && (!isfinite(G) || !isfinite(K)))) {
            ++failed_local;
            continue;
        }
        if (rho <= 0.0 || fabs(w) * rho <= 1e-22) continue;

        int32_t steps = 0;
        const int32_t basin = aim_flow_becke_classify_point(job, pt, rho, g, scratch, &steps);
        if (basin < 0 || basin >= nb) {
            ++failed_local;
            continue;
        }
        const int32_t rep_idx = (job->use_sym && job->pts_rep_idx) ? job->pts_rep_idx[idx] : 0;
        if (aim_flow_becke_accumulate(
                job, utid, need_kin, rep_idx, basin, pt, w, rho, lap, G, K, steps,
                val, pts_cnt, steps_acc, buf_xyz, buf_wts, buf_cnt) != AIM_OK) {
            stop = 1;
            break;
        }
    }
    if (job->block_tag) aim_flow_becke_flush_samples(job, utid, buf_xyz, buf_wts, buf_cnt); /* a batch does not span blocks */
    }

    aim_flow_becke_flush_samples(job, utid, buf_xyz, buf_wts, buf_cnt);
    job->thr_failed[utid] += failed_local;
    free(buf_xyz); free(buf_wts); free(buf_cnt);
    free(kinetic_scratch); free(scratch);
}

static int aim_flow_panel_near_micro(
    const aim_flow_becke_ray_job *rjob,
    const int32_t *act_k,
    int32_t n_act,
    const double *pts)
{
    if (!rjob || rjob->n_micro <= 0 || !rjob->micro_xyz) return 0;
    for (int32_t m = 0; m < n_act; ++m) {
        const double *pk = &pts[3 * act_k[m]];
        for (int32_t i = 0; i < rjob->n_micro; ++i) {
            const double *mc = &rjob->micro_xyz[3 * i];
            const double dx = pk[0] - mc[0];
            const double dy = pk[1] - mc[1];
            const double dz = pk[2] - mc[2];
            if (dx * dx + dy * dy + dz * dz <= 1.0) return 1;
        }
    }
    return 0;
}

static int aim_flow_panel_voronoi_aligned(
    const aim_flow_becke_job *job,
    const int32_t *act_k,
    int32_t n_act_p,
    const double *node_pt,
    const double *node_g,
    int32_t b0)
{
    const int32_t nb = job->n_attractors;
    if (job->basins[b0].beta_radius < 0.05) return 0;
    const double *att0 = job->basins[b0].attractor_xyz;
    const double cap_b0 = job->cap_radius ? job->cap_radius[b0] : fmin(job->basins[b0].beta_radius, 0.55);
    for (int32_t m = 0; m < n_act_p; ++m) {
        const int32_t k = act_k[m];
        const double *pk = &node_pt[3 * k];
        const double *gk = &node_g[3 * k];
        const double dx0 = att0[0] - pk[0];
        const double dy0 = att0[1] - pk[1];
        const double dz0 = att0[2] - pk[2];
        const double d0_sq = dx0 * dx0 + dy0 * dy0 + dz0 * dz0;
        if (d0_sq <= cap_b0 * cap_b0) continue;
        for (int32_t b = 0; b < nb; ++b) {
            if (b == b0) continue;
            const double *attb = job->basins[b].attractor_xyz;
            const double dxb = attb[0] - pk[0];
            const double dyb = attb[1] - pk[1];
            const double dzb = attb[2] - pk[2];
            if (dxb * dxb + dyb * dyb + dzb * dzb <= d0_sq) return 0;
        }
        const double d0 = sqrt(d0_sq);
        const double gn = hypot(hypot(gk[0], gk[1]), gk[2]);
        const double dot = dx0 * gk[0] + dy0 * gk[1] + dz0 * gk[2];
        if (!(gn > 1e-11 && dot > 0.70 * d0 * gn)) return 0;
    }
    return 1;
}

typedef struct aim_flow_becke_sym_plan {
    int32_t enabled;
    int32_t n_rep_mc;
    const double *com;
    const aim_sym_op *ops;
    int32_t n_ops;
    aim_sym_group grp;      /* the operations that the sites and the partition parameters are closed under */
    aim_sym_orbits mc_orb;
    int32_t *att_perm;
    int32_t *rep_off;
    int32_t *rep_coset_ops;
    /* the cells that a ray job integrates on the wedge of the stabilizer of the representative's site: for each orbit the
     * wedge, and the operations that take it onto the whole sphere of every site of the orbit (ray_mult[orbit] of them from
     * ray_off[orbit] in ray_ops: the coset operation of each site times the operations of the wedge) */
    aim_flow_sector *rep_sector;
    int32_t *ray_off;
    int32_t *ray_mult;
    int32_t *ray_ops;
    int32_t any_wedge;
} aim_flow_becke_sym_plan;

static void aim_flow_becke_sym_plan_free(aim_flow_becke_sym_plan *plan)
{
    if (!plan) return;
    aim_sym_orbits_free(&plan->mc_orb);
    aim_sym_group_free(&plan->grp);
    free(plan->att_perm);
    free(plan->rep_off);
    free(plan->rep_coset_ops);
    free(plan->rep_sector);
    free(plan->ray_off);
    free(plan->ray_mult);
    free(plan->ray_ops);
    memset(plan, 0, sizeof(*plan));
}

/* perm[i] = the site of xyz[0..n) that op takes site i to, within tol; 0 if some site has no image or two share one.
 * dev: the largest distance of an image from the nearest site. */
static int aim_flow_becke_site_perm(
    const aim_sym_group *grp, int32_t op, int32_t n, const double *xyz, double tol, int32_t *perm, uint8_t *used,
    double *dev)
{
    memset(used, 0, (size_t)n);
    int ok = 1;
    for (int32_t c = 0; c < n; ++c) {
        double img[3];
        aim_sym_apply_point(&grp->ops[op], grp->com, &xyz[3 * c], img);
        int32_t best = -1;
        double best_d = INFINITY;
        for (int32_t j = 0; j < n; ++j) {
            const double d = aim_flow_distance(img, &xyz[3 * j]);
            if (d < best_d) { best_d = d; best = j; }
        }
        if (best_d > *dev) *dev = best_d;
        if (best < 0 || best_d > tol || used[best]) { ok = 0; perm[c] = -1; continue; }
        used[best] = 1;
        perm[c] = best;
    }
    return ok;
}

/* the index of the operation of grp whose matrix is R within tol (max element), or -1 */
static int32_t aim_flow_becke_find_op(const aim_sym_group *grp, const double R[9], double tol)
{
    for (int32_t k = 0; k < grp->n_ops; ++k) {
        double d = 0.0;
        for (int c = 0; c < 9; ++c) d = fmax(d, fabs(grp->ops[k].R[c] - R[c]));
        if (d < tol) return k;
    }
    return -1;
}

/* The wedge of the stabilizer of each representative site, and the operations that carry it onto the sphere of every site
 * of its orbit: for the site s = c(rep), c being the coset operation of the plan, the operations c h of the wedge's own
 * operations h, which fix the representative. A representative whose stabilizer has no wedge keeps its coset operations
 * and the full sphere. Returns 0 if the operations are not closed (the plan is then unusable). */
static int aim_flow_becke_plan_wedges(aim_flow_becke_sym_plan *plan, int32_t n_mc, const double *mc_xyz, double site_tol)
{
    const aim_sym_group *g = &plan->grp;
    const int32_t n_orb = plan->mc_orb.n_orbits;
    plan->rep_sector = (aim_flow_sector *)calloc((size_t)n_orb, sizeof(aim_flow_sector));
    plan->ray_off = (int32_t *)calloc((size_t)(n_orb + 1), sizeof(int32_t));
    plan->ray_mult = (int32_t *)calloc((size_t)n_orb, sizeof(int32_t));
    if (!plan->rep_sector || !plan->ray_off || !plan->ray_mult) return 0;
    const double match_tol = fmax(1e-6, 100.0 * (g->op_tol > 0.0 ? g->op_tol : 1e-5));
    size_t total = 0;
    for (int32_t oid = 0; oid < n_orb; ++oid) {
        const int32_t rep = plan->mc_orb.rep_sites[oid];
        const double *rp = &mc_xyz[3 * (size_t)rep];
        int32_t stab[AIM_SYM_MAX_OPS];
        int32_t n_stab = 0;
        for (int32_t op = 0; op < g->n_ops && n_stab < AIM_SYM_MAX_OPS; ++op) {
            double img[3];
            aim_sym_apply_point(&g->ops[op], g->com, rp, img);
            if (aim_flow_distance(img, rp) <= site_tol) stab[n_stab++] = op;
        }
        double prefer[3] = {0.0, 0.0, 0.0};
        double dmin = DBL_MAX;
        for (int32_t s = 0; s < n_mc; ++s) {
            if (s == rep) continue;
            const double d = aim_flow_distance(rp, &mc_xyz[3 * (size_t)s]);
            if (d < dmin && d > 1e-9) {
                dmin = d;
                for (int k = 0; k < 3; ++k) prefer[k] = (mc_xyz[3 * (size_t)s + k] - rp[k]) / d;
            }
        }
        aim_flow_sector *sec = &plan->rep_sector[oid];
        aim_flow_sector_full(rp, dmin < DBL_MAX ? prefer : NULL, sec);
        if (n_stab >= 2) (void)aim_flow_sector_build(g, stab, n_stab, rp, dmin < DBL_MAX ? prefer : NULL, NULL, 0, sec);
        const int32_t mult = plan->mc_orb.orbit_mult[oid];
        plan->ray_mult[oid] = sec->fold > 1 ? mult * sec->fold : mult;
        if (sec->fold > 1) plan->any_wedge = 1;
        total += (size_t)plan->ray_mult[oid];
    }
    plan->ray_ops = (int32_t *)malloc(total * sizeof(int32_t));
    if (!plan->ray_ops) return 0;
    int32_t pos = 0;
    for (int32_t oid = 0; oid < n_orb; ++oid) {
        const aim_flow_sector *sec = &plan->rep_sector[oid];
        plan->ray_off[oid] = pos;
        const int32_t mult = plan->mc_orb.orbit_mult[oid];
        for (int32_t m = 0; m < mult; ++m) {
            const int32_t c = plan->rep_coset_ops[plan->rep_off[oid] + m];
            if (sec->fold <= 1) { plan->ray_ops[pos++] = c; continue; }
            for (int32_t k = 0; k < sec->fold; ++k) {
                const double *Rc = g->ops[c].R, *Rh = &sec->ops[9 * k];
                double P[9];
                for (int r = 0; r < 3; ++r) {
                    for (int q = 0; q < 3; ++q) P[3 * r + q] = Rc[3 * r] * Rh[q] + Rc[3 * r + 1] * Rh[3 + q] + Rc[3 * r + 2] * Rh[6 + q];
                }
                const int32_t idx = aim_flow_becke_find_op(g, P, match_tol);
                if (idx < 0) return 0;
                plan->ray_ops[pos++] = idx;
            }
        }
        if (pos - plan->ray_off[oid] != plan->ray_mult[oid]) return 0;
    }
    plan->ray_off[n_orb] = pos;
    return (size_t)pos == total;
}

/* The plan folds the cells of the partition by the operations that take the partition's sites (the centres, the
 * attractors) and its size parameters onto themselves. An operation that does not is left out and the rest, closed to
 * a group, are used; the state records what was left out. */
static void aim_flow_becke_sym_plan_init(
    const aim_ctx *ctx,
    aim_flow_becke_sym_plan *plan,
    const aim_sym_group *sym_grp,
    int32_t n_mc,
    const double *mc_xyz,
    const double *aij,
    int32_t n_attractors,
    const aim_basin_flow_result *basins_out)
{
    memset(plan, 0, sizeof(*plan));
    if (!sym_grp || sym_grp->n_ops <= 1 || !sym_grp->ops || n_mc < 1 || !mc_xyz || n_attractors < 1 || !basins_out) {
        return;
    }
    const double site_tol = sym_grp->site_tol > 0.0 ? sym_grp->site_tol
                                                    : (sym_grp->geom_tol > 0.0 ? 10.0 * sym_grp->geom_tol : 1e-5);
    const int32_t n_found = sym_grp->n_ops;
    double *att_xyz = (double *)malloc((size_t)n_attractors * 3u * sizeof(double));
    int32_t *perm = (int32_t *)malloc((size_t)(n_mc > n_attractors ? n_mc : n_attractors) * sizeof(int32_t));
    uint8_t *used = (uint8_t *)malloc((size_t)(n_mc > n_attractors ? n_mc : n_attractors));
    double *dev = (double *)calloc((size_t)n_found, sizeof(double));
    uint8_t keep[AIM_SYM_MAX_OPS];
    if (!att_xyz || !perm || !used || !dev || n_found > AIM_SYM_MAX_OPS) {
        free(att_xyz); free(perm); free(used); free(dev);
        return;
    }
    for (int32_t b = 0; b < n_attractors; ++b) memcpy(&att_xyz[3 * b], basins_out[b].attractor_xyz, 3u * sizeof(double));
    memset(keep, 0, sizeof(keep));
    keep[0] = 1;
    for (int32_t op = 1; op < n_found; ++op) {
        double d = 0.0;
        int ok = aim_flow_becke_site_perm(sym_grp, op, n_attractors, att_xyz, site_tol, perm, used, &d);
        if (ok) ok = aim_flow_becke_site_perm(sym_grp, op, n_mc, mc_xyz, site_tol, perm, used, &d);
        if (ok && aij) {
            /* the size parameters follow from the positions of the saddles: they agree to the site tolerance in length
             * over the bond length of the pair, about one bohr */
            for (int32_t i = 0; i < n_mc && ok; ++i) {
                for (int32_t j = 0; j < n_mc; ++j) {
                    if (fabs(aij[(size_t)i * (size_t)n_mc + (size_t)j] -
                             aij[(size_t)perm[i] * (size_t)n_mc + (size_t)perm[j]]) > site_tol) {
                        ok = 0;
                        break;
                    }
                }
            }
        }
        keep[op] = (uint8_t)(ok ? 1 : 0);
        dev[op] = d;
    }
    free(att_xyz); free(perm); free(used);
    int32_t n_valid = 0;
    for (int32_t op = 0; op < n_found; ++op) n_valid += keep[op] ? 1 : 0;
    (void)aim_sym_keep_closure(sym_grp, keep, dev);
    double worst_dev = 0.0;
    for (int32_t op = 1; op < n_found; ++op) if (!keep[op] && dev[op] > worst_dev) worst_dev = dev[op];
    free(dev);
    (void)n_valid;
    if (aim_sym_group_subset(sym_grp, keep, &plan->grp) != AIM_OK) { memset(plan, 0, sizeof(*plan)); return; }
    plan->grp.site_tol = site_tol;
    if (plan->grp.n_ops < n_found) {
        aim_sym_state_note_site_closure(ctx, "Becke partition", n_found, plan->grp.n_ops, worst_dev, site_tol);
    }
    if (plan->grp.n_ops <= 1) { aim_flow_becke_sym_plan_free(plan); return; }
    const aim_sym_group *g = &plan->grp;

    if (aim_sym_build_orbits(g, n_mc, mc_xyz, 0.0, &plan->mc_orb) != AIM_OK || plan->mc_orb.n_orbits < 1) {
        aim_flow_becke_sym_plan_free(plan);
        return;
    }
    const int32_t n_ops = g->n_ops;
    const int32_t n_orb = plan->mc_orb.n_orbits;
    plan->att_perm = (int32_t *)malloc((size_t)n_ops * (size_t)n_attractors * sizeof(int32_t));
    plan->rep_off = (int32_t *)calloc((size_t)(n_orb + 1), sizeof(int32_t));
    plan->rep_coset_ops = (int32_t *)malloc((size_t)n_mc * sizeof(int32_t));
    if (!plan->att_perm || !plan->rep_off || !plan->rep_coset_ops) {
        aim_flow_becke_sym_plan_free(plan);
        return;
    }
    int ok = 1;
    int32_t pos = 0;
    for (int32_t oid = 0; oid < n_orb && ok; ++oid) {
        const int32_t rep = plan->mc_orb.rep_sites[oid];
        const int32_t mult = plan->mc_orb.orbit_mult[oid];
        plan->rep_off[oid] = pos;
        if (rep < 0 || rep >= n_mc || mult < 1 || plan->mc_orb.site_rep_op[rep] != 0) {
            ok = 0;
            break;
        }
        if (pos >= n_mc) { ok = 0; break; }
        plan->rep_coset_ops[pos++] = 0;
        for (int32_t s = 0; s < n_mc; ++s) {
            if (s == rep || plan->mc_orb.site_orbit_id[s] != oid) continue;
            const int32_t op = plan->mc_orb.site_rep_op[s];
            if (op <= 0 || op >= n_ops || pos >= n_mc) { ok = 0; break; }
            double img[3];
            aim_sym_apply_point(&g->ops[op], g->com, &mc_xyz[3 * rep], img);
            if (aim_flow_distance(img, &mc_xyz[3 * s]) > site_tol) { ok = 0; break; }
            plan->rep_coset_ops[pos++] = op;
        }
        if (pos - plan->rep_off[oid] != mult) ok = 0;
    }
    plan->rep_off[n_orb] = pos;
    if (pos != n_mc) ok = 0;
    for (int32_t b = 0; b < n_attractors; ++b) plan->att_perm[b] = b;
    if (ok) {
        double *ax = (double *)malloc((size_t)n_attractors * 3u * sizeof(double));
        int32_t *ap = (int32_t *)malloc((size_t)n_attractors * sizeof(int32_t));
        uint8_t *au = (uint8_t *)malloc((size_t)n_attractors);
        if (!ax || !ap || !au) ok = 0;
        else {
            for (int32_t b = 0; b < n_attractors; ++b) memcpy(&ax[3 * b], basins_out[b].attractor_xyz, 3u * sizeof(double));
            for (int32_t op = 1; op < n_ops && ok; ++op) {
                double d = 0.0;
                ok = aim_flow_becke_site_perm(g, op, n_attractors, ax, site_tol, ap, au, &d);
                if (ok) memcpy(&plan->att_perm[(size_t)op * (size_t)n_attractors], ap, (size_t)n_attractors * sizeof(int32_t));
            }
        }
        free(ax); free(ap); free(au);
    }
    if (ok) ok = aim_flow_becke_plan_wedges(plan, n_mc, mc_xyz, site_tol);
    /* every site its own orbit and no wedge: nothing to project */
    if (!ok || (n_orb >= n_mc && !plan->any_wedge)) {
        aim_flow_becke_sym_plan_free(plan);
        return;
    }
    plan->enabled = 1;
    plan->n_rep_mc = n_orb;
    plan->com = g->com;
    plan->ops = g->ops;
    plan->n_ops = n_ops;
}

static void aim_flow_becke_apply_sym_plan(aim_flow_becke_job *job, const aim_flow_becke_sym_plan *plan)
{
    if (!job || !plan || !plan->enabled) return;
    job->use_sym = 1;
    memcpy(job->sym_com, plan->com, sizeof(job->sym_com));
    job->sym_ops = plan->ops;
    job->n_sym_ops = plan->n_ops;
    job->att_perm = plan->att_perm;
    job->rep_mult = plan->mc_orb.orbit_mult;
    job->rep_off = plan->rep_off;
    job->rep_coset_ops = plan->rep_coset_ops;
}

static void aim_flow_becke_ray_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    aim_flow_becke_ray_job *rjob = (aim_flow_becke_ray_job *)arg;
    aim_flow_becke_job *job = &rjob->base;
    const int32_t nb = job->n_attractors;
    const int32_t n_mc = rjob->n_mc;
    const int32_t utid = (tid >= 0 && tid < job->n_threads) ? tid : 0;
    if (job->thr_status[utid] != AIM_OK) return;
    const size_t scratch_elems = job->source
        ? (job->source->n_scratch > 0 ? (size_t)job->source->n_scratch : 1u)
        : ((size_t)job->wfn->nao > 0 && (size_t)job->wfn->nao <= SIZE_MAX / (10u * sizeof(double))
               ? 10u * (size_t)job->wfn->nao : 0u);
    if (scratch_elems == 0u || scratch_elems > SIZE_MAX / sizeof(double)) {
        job->thr_status[utid] = AIM_ERR_RANGE;
        return;
    }
    double *scratch = (double *)malloc(scratch_elems * sizeof(double));
    double *kinetic_scratch = NULL;
    if (job->kinetic_eval) {
        const size_t k_elems = job->kinetic_n_scratch > 0 ? (size_t)job->kinetic_n_scratch : 1u;
        kinetic_scratch = (double *)malloc(k_elems * sizeof(double));
    }
    double *dist = (double *)malloc((size_t)n_mc * sizeof(double));
    double *pw = (double *)malloc((size_t)n_mc * sizeof(double));
    double *buf_xyz = job->emit_samples
        ? (double *)malloc((size_t)nb * AIM_BECKE_BATCH * 3u * sizeof(double)) : NULL;
    double *buf_wts = job->emit_samples
        ? (double *)malloc((size_t)nb * AIM_BECKE_BATCH * sizeof(double)) : NULL;
    int32_t *buf_cnt = job->emit_samples
        ? (int32_t *)calloc((size_t)nb, sizeof(int32_t)) : NULL;
    if (!scratch || (job->kinetic_eval && !kinetic_scratch) || !dist || !pw ||
        (job->emit_samples && (!buf_xyz || !buf_wts || !buf_cnt))) {
        free(scratch); free(kinetic_scratch); free(dist); free(pw);
        free(buf_xyz); free(buf_wts); free(buf_cnt);
        job->thr_status[utid] = AIM_ERR_NOMEM;
        return;
    }
    aim_flow_state state = {
        job->wfn, job->source, job->kinetic_eval, job->kinetic_user, kinetic_scratch,
        NULL, scratch, NULL, 0, NULL
    };
    const int32_t need_kin = (!job->source || job->kinetic_eval) ? 1 : 0;
    int64_t *pts_cnt = &job->thr_pts[(size_t)utid * (size_t)nb];
    int64_t *steps_acc = &job->thr_steps[(size_t)utid * (size_t)nb];
    int64_t failed_local = 0;
    const double R_mk = 4.5;

    for (aim_int blk = begin; blk < end && job->thr_status[utid] == AIM_OK; ++blk) {
    double *val = &job->blk_val[(size_t)blk * (size_t)nb * (size_t)AIM_BECKE_PROPERTIES];
    const size_t blk_lo = (size_t)blk * job->block_size;
    const size_t blk_hi = (blk_lo + job->block_size < rjob->n_rays) ? blk_lo + job->block_size : rjob->n_rays;
    if (job->block_tag) job->block_tag[utid] = (int64_t)blk;
    for (size_t ray = blk_lo; ray < blk_hi && job->thr_status[utid] == AIM_OK; ++ray) {
        const aim_int idx = (aim_int)ray;
        int32_t rep_idx = 0;
        {
            int32_t lo = 0, hi = rjob->n_rep_mc;
            while (hi - lo > 1) {
                const int32_t mid = (lo + hi) / 2;
                if ((size_t)idx >= rjob->ray_start[mid]) lo = mid;
                else hi = mid;
            }
            rep_idx = lo;
        }
        const int32_t a = (job->use_sym && rjob->rep_mc_sites) ? rjob->rep_mc_sites[rep_idx] : rep_idx;
        const int32_t rem = (int32_t)((size_t)idx - rjob->ray_start[rep_idx]);
        const double *rep_d3 = rjob->rep_ang_d3[rep_idx];
        const double ux = rep_d3[3 * rem + 0];
        const double uy = rep_d3[3 * rem + 1];
        const double uz = rep_d3[3 * rem + 2];
        double u[3];
        if (rjob->rotate && rjob->rep_ang_rotate[rep_idx]) {
            u[0] = (3.0 * ux - 2.0 * uy + 6.0 * uz) / 7.0;
            u[1] = (6.0 * ux + 3.0 * uy - 2.0 * uz) / 7.0;
            u[2] = (-2.0 * ux + 6.0 * uy + 3.0 * uz) / 7.0;
        } else {
            u[0] = ux; u[1] = uy; u[2] = uz;
        }
        const double wa = rjob->rep_ang_w[rep_idx][rem];
        const double *Ac = &rjob->mc_xyz[3 * (size_t)a];
        int32_t prev_end_basin = -1;
        int32_t prev_end_steps = 0;
        if (nb == 1) {
            prev_end_basin = 0;
        } else {
            double r0 = 0.0, g0[3] = {0.0, 0.0, 0.0};
            if (aim_flow_becke_eval_rg(job->wfn, job->source, Ac, scratch, &r0, g0) && r0 > 0.0) {
                prev_end_basin = aim_flow_becke_classify_point(
                    job, Ac, r0, g0, scratch, &prev_end_steps);
            }
        }

        for (int32_t p = 0; p < rjob->n_panels && job->thr_status[utid] == AIM_OK; ++p) {
            const double x_lo = (double)p / (double)rjob->n_panels;
            const double x_hi = (double)(p + 1) / (double)rjob->n_panels;
            const double half_dx = 0.5 * (x_hi - x_lo);
            const double mid_x = 0.5 * (x_lo + x_hi);
            const int32_t lo_basin = prev_end_basin;
            int32_t boundary_steps = prev_end_steps;
            prev_end_steps = 0;
            int32_t hi_basin = -1;
            if (nb == 1) {
                hi_basin = 0;
            } else if (p + 1 < rjob->n_panels) {
                const double xh3 = x_hi * x_hi * x_hi;
                if (xh3 < 1.0 - 1e-15) {
                    const double rh = -R_mk * log(1.0 - xh3);
                    const double pth[3] = {Ac[0] + rh * u[0], Ac[1] + rh * u[1], Ac[2] + rh * u[2]};
                    const double wbh = aim_flow_becke_weight(
                        n_mc, rjob->mc_xyz, rjob->rab, rjob->aij, a, pth, dist, pw);
                    if (wbh > 1e-16 && !aim_flow_node_outside_cell(job->source, pth)) {
                        double rh_val = 0.0, gh[3] = {0.0, 0.0, 0.0};
                        if (aim_flow_becke_eval_rg(job->wfn, job->source, pth, scratch, &rh_val, gh) &&
                            wbh * rh_val > 1e-14) {
                            int32_t hst = 0;
                            hi_basin = aim_flow_becke_classify_point(
                                job, pth, rh_val, gh, scratch, &hst);
                            boundary_steps += hst;
                        }
                    }
                }
            }
            prev_end_basin = hi_basin;

            double node_xm[AIM_BECKE_PANEL_NODES];
            double node_pt[AIM_BECKE_PANEL_NODES][3];
            double node_w[AIM_BECKE_PANEL_NODES];
            double node_rho[AIM_BECKE_PANEL_NODES];
            double node_g[AIM_BECKE_PANEL_NODES][3];
            double node_lap[AIM_BECKE_PANEL_NODES];
            double node_G[AIM_BECKE_PANEL_NODES];
            double node_K[AIM_BECKE_PANEL_NODES];
            int32_t node_basin[AIM_BECKE_PANEL_NODES];
            int32_t node_steps[AIM_BECKE_PANEL_NODES];
            int32_t act_k[AIM_BECKE_PANEL_NODES];
            int32_t n_act_p = 0;
            double panel_mass = 0.0;

            for (int32_t k = 0; k < AIM_BECKE_PANEL_NODES; ++k) {
                node_basin[k] = -1;
                node_steps[k] = 0;
                const double xm = mid_x + half_dx * rjob->gl_x[k];
                const double x3 = xm * xm * xm;
                if (x3 >= 1.0 - 1e-15) continue;
                const double r = -R_mk * log(1.0 - x3);
                const double wr_s = (half_dx * rjob->gl_w[k]) *
                                    (3.0 * R_mk * xm * xm / (1.0 - x3)) * r * r;
                const double pt[3] = {Ac[0] + r * u[0], Ac[1] + r * u[1], Ac[2] + r * u[2]};
                const double wb = aim_flow_becke_weight(
                    n_mc, rjob->mc_xyz, rjob->rab, rjob->aij, a, pt, dist, pw);
                if (!(wb > 1e-16) || aim_flow_node_outside_cell(job->source, pt)) continue;
                const double w = wr_s * wa * wb;
                double rho = 0.0, g[3] = {0.0, 0.0, 0.0}, G = 0.0, K = 0.0, lap = 0.0;
                aim_flow_fields(&state, pt, &rho, (nb > 1) ? g : NULL, NULL,
                                job->check_flux ? &lap : NULL,
                                need_kin ? &G : NULL, need_kin ? &K : NULL);
                if (!isfinite(rho) || !isfinite(lap) || !isfinite(g[0]) || !isfinite(g[1]) || !isfinite(g[2]) ||
                    (need_kin && (!isfinite(G) || !isfinite(K)))) {
                    ++failed_local;
                    continue;
                }
                if (rho <= 0.0 || fabs(w) * rho <= 1e-22) continue;
                node_xm[k] = xm;
                node_pt[k][0] = pt[0]; node_pt[k][1] = pt[1]; node_pt[k][2] = pt[2];
                node_w[k] = w;
                node_rho[k] = rho;
                node_g[k][0] = g[0]; node_g[k][1] = g[1]; node_g[k][2] = g[2];
                node_lap[k] = lap;
                node_G[k] = G;
                node_K[k] = K;
                panel_mass += fabs(w) * rho;
                act_k[n_act_p++] = k;
            }
            if (nb == 1) {
                for (int32_t m = 0; m < n_act_p; ++m) node_basin[act_k[m]] = 0;
            } else {
                const int near_micro = aim_flow_panel_near_micro(rjob, act_k, n_act_p, &node_pt[0][0]);
                const double seg_len = n_act_p >= 2
                    ? aim_flow_distance(node_pt[act_k[0]], node_pt[act_k[n_act_p - 1]]) : 0.0;
                const double max_seg = n_act_p >= 2
                    ? fmax(0.75, 0.65 * aim_flow_distance(Ac, node_pt[act_k[0]])) : 0.0;
                int32_t fast_b = -1;
                if (!near_micro && n_act_p >= 2 && lo_basin >= 0 && lo_basin < nb &&
                    hi_basin == lo_basin && seg_len <= max_seg &&
                    aim_flow_panel_voronoi_aligned(job, act_k, n_act_p, &node_pt[0][0], &node_g[0][0], lo_basin)) {
                    fast_b = lo_basin;
                }
                if (fast_b >= 0) {
                    for (int32_t m = 0; m < n_act_p; ++m) {
                        node_basin[act_k[m]] = fast_b;
                        node_steps[act_k[m]] = 0;
                    }
                } else if (!near_micro && n_act_p >= 4 && seg_len <= max_seg) {
                    const int32_t k0 = act_k[0];
                    const int32_t km = act_k[n_act_p / 2];
                    const int32_t k1 = act_k[n_act_p - 1];
                    node_basin[k0] = aim_flow_becke_classify_point(
                        job, node_pt[k0], node_rho[k0], node_g[k0], scratch, &node_steps[k0]);
                    node_basin[km] = aim_flow_becke_classify_point(
                        job, node_pt[km], node_rho[km], node_g[km], scratch, &node_steps[km]);
                    node_basin[k1] = aim_flow_becke_classify_point(
                        job, node_pt[k1], node_rho[k1], node_g[k1], scratch, &node_steps[k1]);
                    const int32_t b0 = node_basin[k0];
                    if (b0 >= 0 && b0 < nb && node_basin[km] == b0 && node_basin[k1] == b0 &&
                        (lo_basin < 0 || lo_basin == b0) && (hi_basin < 0 || hi_basin == b0) &&
                        aim_flow_panel_voronoi_aligned(job, act_k, n_act_p, &node_pt[0][0], &node_g[0][0], b0)) {
                        fast_b = b0;
                    }
                    for (int32_t m = 0; m < n_act_p; ++m) {
                        const int32_t k = act_k[m];
                        if (node_basin[k] < 0) {
                            if (fast_b >= 0) {
                                node_basin[k] = fast_b;
                                node_steps[k] = 0;
                            } else {
                                node_basin[k] = aim_flow_becke_classify_point(
                                    job, node_pt[k], node_rho[k], node_g[k], scratch, &node_steps[k]);
                            }
                        }
                        if (node_basin[k] < 0 || node_basin[k] >= nb) {
                            node_basin[k] = -1;
                            ++failed_local;
                        }
                    }
                } else {
                    for (int32_t m = 0; m < n_act_p; ++m) {
                        const int32_t k = act_k[m];
                        node_basin[k] = aim_flow_becke_classify_point(
                            job, node_pt[k], node_rho[k], node_g[k], scratch, &node_steps[k]);
                        if (node_basin[k] < 0 || node_basin[k] >= nb) {
                            node_basin[k] = -1;
                            ++failed_local;
                        }
                    }
                }
            }

            double cuts[AIM_BECKE_PANEL_NODES + 3];
            cuts[0] = x_lo;
            int32_t n_sub = 0;
            int32_t bisect_steps = boundary_steps;
            if (panel_mass > 1e-12) {
                double brk_x[AIM_BECKE_PANEL_NODES + 2];
                int32_t brk_b[AIM_BECKE_PANEL_NODES + 2];
                int32_t n_brk = 0;
                if (lo_basin >= 0 && lo_basin < nb) {
                    brk_x[n_brk] = x_lo;
                    brk_b[n_brk++] = lo_basin;
                }
                for (int32_t k = 0; k < AIM_BECKE_PANEL_NODES; ++k) {
                    if (node_basin[k] >= 0 && node_basin[k] < nb) {
                        brk_x[n_brk] = node_xm[k];
                        brk_b[n_brk++] = node_basin[k];
                    }
                }
                if (hi_basin >= 0 && hi_basin < nb) {
                    brk_x[n_brk] = x_hi;
                    brk_b[n_brk++] = hi_basin;
                }
                for (int32_t j = 1; j < n_brk; ++j) {
                    if (brk_b[j] != brk_b[j - 1]) {
                        double lo = brk_x[j - 1];
                        double hi = brk_x[j];
                        const int32_t bl = brk_b[j - 1];
                        int bisect_ok = 1;
                        for (int bi = 0; bi < 10; ++bi) {
                            const double mid = 0.5 * (lo + hi);
                            const double m3 = mid * mid * mid;
                            if (m3 >= 1.0 - 1e-15) { bisect_ok = 0; break; }
                            const double rm = -R_mk * log(1.0 - m3);
                            const double pmid[3] = {
                                Ac[0] + rm * u[0], Ac[1] + rm * u[1], Ac[2] + rm * u[2]};
                            double rmid = 0.0, gmid[3] = {0.0, 0.0, 0.0};
                            if (!aim_flow_becke_eval_rg(job->wfn, job->source, pmid, scratch, &rmid, gmid)) {
                                bisect_ok = 0;
                                break;
                            }
                            int32_t bsteps = 0;
                            const int32_t bmid = aim_flow_becke_classify_point(
                                job, pmid, rmid, gmid, scratch, &bsteps);
                            bisect_steps += bsteps;
                            if (bmid < 0) { bisect_ok = 0; break; }
                            if (bmid == bl) lo = mid;
                            else hi = mid;
                        }
                        if (bisect_ok) cuts[++n_sub] = 0.5 * (lo + hi);
                    }
                }
            }

            if (n_sub == 0) {
                for (int32_t k = 0; k < AIM_BECKE_PANEL_NODES; ++k) {
                    if (node_basin[k] < 0) continue;
                    const int32_t steps = node_steps[k] + bisect_steps;
                    bisect_steps = 0;
                    if (aim_flow_becke_accumulate(
                            job, utid, need_kin, rep_idx, node_basin[k], node_pt[k], node_w[k],
                            node_rho[k], node_lap[k], node_G[k], node_K[k], steps,
                            val, pts_cnt, steps_acc, buf_xyz, buf_wts, buf_cnt) != AIM_OK) {
                        break;
                    }
                }
            } else {
                cuts[++n_sub] = x_hi;
                for (int32_t s = 0; s < n_sub && job->thr_status[utid] == AIM_OK; ++s) {
                    const double sub_lo = cuts[s];
                    const double sub_hi = cuts[s + 1];
                    if (sub_hi - sub_lo <= 1e-15) continue;
                    const double sub_half = 0.5 * (sub_hi - sub_lo);
                    const double sub_mid = 0.5 * (sub_lo + sub_hi);
                    double sub_pt[AIM_BECKE_PANEL_NODES][3];
                    double sub_w[AIM_BECKE_PANEL_NODES];
                    double sub_rho[AIM_BECKE_PANEL_NODES];
                    double sub_g[AIM_BECKE_PANEL_NODES][3];
                    double sub_lap[AIM_BECKE_PANEL_NODES];
                    double sub_G[AIM_BECKE_PANEL_NODES];
                    double sub_K[AIM_BECKE_PANEL_NODES];
                    int32_t sub_basin[AIM_BECKE_PANEL_NODES];
                    int32_t sub_steps[AIM_BECKE_PANEL_NODES];
                    int32_t active_idx[AIM_BECKE_PANEL_NODES];
                    int32_t n_act = 0;
                    for (int32_t k = 0; k < AIM_BECKE_PANEL_NODES; ++k) {
                        sub_basin[k] = -1;
                        sub_steps[k] = 0;
                        const double xm = sub_mid + sub_half * rjob->gl_x[k];
                        const double x3 = xm * xm * xm;
                        if (x3 >= 1.0 - 1e-15) continue;
                        const double r = -R_mk * log(1.0 - x3);
                        const double wr_s = (sub_half * rjob->gl_w[k]) *
                                            (3.0 * R_mk * xm * xm / (1.0 - x3)) * r * r;
                        const double pt[3] = {
                            Ac[0] + r * u[0], Ac[1] + r * u[1], Ac[2] + r * u[2]};
                        const double wb = aim_flow_becke_weight(
                            n_mc, rjob->mc_xyz, rjob->rab, rjob->aij, a, pt, dist, pw);
                        if (!(wb > 1e-16) || aim_flow_node_outside_cell(job->source, pt)) continue;
                        const double w = wr_s * wa * wb;
                        double rho = 0.0, g[3] = {0.0, 0.0, 0.0}, G = 0.0, K = 0.0, lap = 0.0;
                        aim_flow_fields(&state, pt, &rho, (nb > 1) ? g : NULL, NULL,
                                        job->check_flux ? &lap : NULL,
                                        need_kin ? &G : NULL, need_kin ? &K : NULL);
                        if (!isfinite(rho) || !isfinite(lap) || !isfinite(g[0]) ||
                            !isfinite(g[1]) || !isfinite(g[2]) ||
                            (need_kin && (!isfinite(G) || !isfinite(K)))) {
                            ++failed_local;
                            continue;
                        }
                        if (rho <= 0.0 || fabs(w) * rho <= 1e-22) continue;
                        sub_pt[k][0] = pt[0]; sub_pt[k][1] = pt[1]; sub_pt[k][2] = pt[2];
                        sub_w[k] = w;
                        sub_rho[k] = rho;
                        sub_g[k][0] = g[0]; sub_g[k][1] = g[1]; sub_g[k][2] = g[2];
                        sub_lap[k] = lap;
                        sub_G[k] = G;
                        sub_K[k] = K;
                        active_idx[n_act++] = k;
                    }
                    int32_t fast_basin = -1;
                    if (!aim_flow_panel_near_micro(rjob, active_idx, n_act, &sub_pt[0][0]) &&
                        (sub_hi - sub_lo) <= 0.07 && n_act >= 4) {
                        const int32_t k0 = active_idx[0];
                        const int32_t km = active_idx[n_act / 2];
                        const int32_t k1 = active_idx[n_act - 1];
                        sub_basin[k0] = aim_flow_becke_classify_point(
                            job, sub_pt[k0], sub_rho[k0], sub_g[k0], scratch, &sub_steps[k0]);
                        sub_basin[km] = aim_flow_becke_classify_point(
                            job, sub_pt[km], sub_rho[km], sub_g[km], scratch, &sub_steps[km]);
                        sub_basin[k1] = aim_flow_becke_classify_point(
                            job, sub_pt[k1], sub_rho[k1], sub_g[k1], scratch, &sub_steps[k1]);
                        if (sub_basin[k0] >= 0 && sub_basin[k0] < nb &&
                            job->basins[sub_basin[k0]].beta_radius >= 0.05 &&
                            sub_basin[k0] == sub_basin[km] && sub_basin[k0] == sub_basin[k1]) {
                            fast_basin = sub_basin[k0];
                        }
                    }
                    for (int32_t m = 0; m < n_act; ++m) {
                        const int32_t k = active_idx[m];
                        int32_t steps = sub_steps[k];
                        int32_t basin = sub_basin[k];
                        if (basin < 0 && fast_basin >= 0) {
                            basin = fast_basin;
                            steps = 0;
                        } else if (basin < 0) {
                            basin = aim_flow_becke_classify_point(
                                job, sub_pt[k], sub_rho[k], sub_g[k], scratch, &steps);
                        }
                        if (basin < 0 || basin >= nb) {
                            ++failed_local;
                            continue;
                        }
                        steps += bisect_steps;
                        bisect_steps = 0;
                        if (aim_flow_becke_accumulate(
                                job, utid, need_kin, rep_idx, basin, sub_pt[k], sub_w[k],
                                sub_rho[k], sub_lap[k], sub_G[k], sub_K[k], steps,
                                val, pts_cnt, steps_acc, buf_xyz, buf_wts, buf_cnt) != AIM_OK) {
                            break;
                        }
                    }
                }
            }
        }
    }

    if (job->block_tag) aim_flow_becke_flush_samples(job, utid, buf_xyz, buf_wts, buf_cnt); /* a batch does not span blocks */
    }
    aim_flow_becke_flush_samples(job, utid, buf_xyz, buf_wts, buf_cnt);
    job->thr_failed[utid] += failed_local;
    free(buf_xyz); free(buf_wts); free(buf_cnt);
    free(dist); free(pw);
    free(kinetic_scratch); free(scratch);
}

static int32_t aim_flow_run_becke_rays(
    aim_ctx *ctx, const aim_wfn *wfn, const aim_density_source *source,
    int32_t n_attractors, aim_basin_flow_result *basins,
    const double *trap_center_xyz, const double *trap_radius, const double *cap_radius,
    int32_t n_mc, const double *mc_xyz, const double *rab, const double *aij,
    const aim_flow_becke_sym_plan *sym_plan,
    int32_t has_micro, int32_t n_micro, const double *micro_xyz,
    int32_t n_panels, int32_t ang_deg, int32_t rotate,
    double cutoff, double rho_floor, int32_t check_flux,
    aim_flow_sample_sink_fn sample_sink, void *sample_user, aim_flow_sink_buf *blk_buf,
    int32_t n_threads,
    double *val_out, int64_t *pts_out, int64_t *steps_out, int64_t *failed_out,
    int32_t *nang_out)
{
    if (!basins || !mc_xyz || !val_out || !pts_out || !steps_out || !failed_out ||
        n_mc < 1 || n_panels < 1 || ang_deg < 3 || n_attractors < 1 || n_threads < 1) {
        return AIM_ERR_ARG;
    }

    int32_t nang = 0;
    double *ang_d3 = NULL, *ang_w = NULL;
    int32_t s2_rc = aim_quad_s2_rule_for_degree(ang_deg, 0, &nang, &ang_d3, &ang_w);
    if (s2_rc != AIM_OK || nang <= 0) {
        free(ang_d3); free(ang_w);
        return (s2_rc == AIM_OK) ? AIM_ERR_CONVERGE : s2_rc;
    }
    const int32_t n_rep_mc = (sym_plan && sym_plan->enabled) ? sym_plan->n_rep_mc : n_mc;
    if (nang > 0 && (size_t)n_rep_mc > (size_t)INT32_MAX / (size_t)nang) {
        free(ang_d3); free(ang_w);
        return AIM_ERR_RANGE;
    }
    /* A representative whose site has a stabilizer is integrated on the wedge of it (its rule, the operations of the plan
     * carry it onto the sphere of every site of the orbit); the others, on the Lebedev rule of the sphere. */
    int32_t *rep_n = (int32_t *)calloc((size_t)n_rep_mc, sizeof(int32_t));
    const double **rep_d3 = (const double **)calloc((size_t)n_rep_mc, sizeof(double *));
    const double **rep_w = (const double **)calloc((size_t)n_rep_mc, sizeof(double *));
    uint8_t *rep_rot = (uint8_t *)calloc((size_t)n_rep_mc, sizeof(uint8_t));
    size_t *ray_start = (size_t *)calloc((size_t)n_rep_mc + 1u, sizeof(size_t));
    double **own_d3 = (double **)calloc((size_t)n_rep_mc, sizeof(double *));
    double **own_w = (double **)calloc((size_t)n_rep_mc, sizeof(double *));
    int32_t rule_rc = (rep_n && rep_d3 && rep_w && rep_rot && ray_start && own_d3 && own_w) ? AIM_OK : AIM_ERR_NOMEM;
    int32_t nang_max = nang;
    for (int32_t r = 0; r < n_rep_mc && rule_rc == AIM_OK; ++r) {
        rep_n[r] = nang; rep_d3[r] = ang_d3; rep_w[r] = ang_w; rep_rot[r] = 1;
        if (sym_plan && sym_plan->enabled && sym_plan->rep_sector && sym_plan->rep_sector[r].fold > 1) {
            int32_t nw = 0;
            rule_rc = aim_flow_sector_rule(&sym_plan->rep_sector[r], ang_deg, rotate ? 1 : 0, &nw, &own_d3[r], &own_w[r]);
            if (rule_rc != AIM_OK) break;
            rep_n[r] = nw; rep_d3[r] = own_d3[r]; rep_w[r] = own_w[r]; rep_rot[r] = 0;
            if (nw > nang_max) nang_max = nw;
        }
        ray_start[r + 1] = ray_start[r] + (size_t)rep_n[r];
    }
    if (rule_rc != AIM_OK) {
        for (int32_t r = 0; own_d3 && own_w && r < n_rep_mc; ++r) { free(own_d3[r]); free(own_w[r]); }
        free(rep_n); free(rep_d3); free(rep_w); free(rep_rot); free(ray_start); free(own_d3); free(own_w);
        free(ang_d3); free(ang_w);
        return rule_rc;
    }
    if (nang_out) *nang_out = nang_max;
    const size_t n_rays = ray_start[n_rep_mc];

    const size_t block_size = aim_flow_becke_block_size(n_rays);
    const size_t n_blocks = aim_flow_becke_block_count(n_rays, block_size);
    double *blk_val = (n_blocks <= SIZE_MAX / ((size_t)n_attractors * (size_t)AIM_BECKE_PROPERTIES * sizeof(double)))
        ? (double *)calloc((n_blocks > 0u ? n_blocks : 1u) * (size_t)n_attractors * (size_t)AIM_BECKE_PROPERTIES, sizeof(double))
        : NULL;
    int64_t *thr_pts = (int64_t *)calloc((size_t)n_threads * (size_t)n_attractors, sizeof(int64_t));
    int64_t *thr_steps = (int64_t *)calloc((size_t)n_threads * (size_t)n_attractors, sizeof(int64_t));
    int64_t *thr_failed = (int64_t *)calloc((size_t)n_threads, sizeof(int64_t));
    int32_t *thr_status = (int32_t *)calloc((size_t)n_threads, sizeof(int32_t));
    if (!blk_val || !thr_pts || !thr_steps || !thr_failed || !thr_status) {
        for (int32_t r = 0; r < n_rep_mc; ++r) { free(own_d3[r]); free(own_w[r]); }
        free(rep_n); free(rep_d3); free(rep_w); free(rep_rot); free(ray_start); free(own_d3); free(own_w);
        free(ang_d3); free(ang_w);
        free(blk_val); free(thr_pts); free(thr_steps); free(thr_failed); free(thr_status);
        return AIM_ERR_NOMEM;
    }
    /* a sink that is handed the samples in block order, whichever thread made them */
    if (blk_buf && sample_sink && aim_flow_sink_buf_blocks_prepare(blk_buf, n_blocks) != AIM_OK) {
        for (int32_t r = 0; r < n_rep_mc; ++r) { free(own_d3[r]); free(own_w[r]); }
        free(rep_n); free(rep_d3); free(rep_w); free(rep_rot); free(ray_start); free(own_d3); free(own_w);
        free(ang_d3); free(ang_w);
        free(blk_val); free(thr_pts); free(thr_steps); free(thr_failed); free(thr_status);
        return AIM_ERR_NOMEM;
    }

    aim_flow_becke_ray_job rjob;
    memset(&rjob, 0, sizeof(rjob));
    rjob.base.wfn = wfn;
    rjob.base.source = source;
    if (ctx && (!source || source != &ctx->guide)) {
        rjob.base.kinetic_eval = ctx->kinetic_eval;
        rjob.base.kinetic_user = ctx->kinetic_user;
        rjob.base.kinetic_n_scratch = ctx->kinetic_n_scratch;
    }
    rjob.base.n_attractors = n_attractors;
    rjob.base.basins = basins;
    rjob.base.trap_center_xyz = trap_center_xyz;
    rjob.base.trap_radius = trap_radius;
    rjob.base.cap_radius = cap_radius;
    rjob.base.cutoff = cutoff;
    rjob.base.rho_floor = rho_floor;
    rjob.base.check_flux = check_flux;
    rjob.base.emit_samples = (sample_sink != NULL) ? 1 : 0;
    rjob.base.sample_sink = sample_sink;
    rjob.base.sample_user = sample_user;
    rjob.base.n_threads = n_threads;
    rjob.base.blk_val = blk_val;
    rjob.base.block_size = block_size;
    rjob.base.block_tag = (blk_buf && sample_sink) ? blk_buf->cur_block : NULL;
    rjob.n_rays = n_rays;
    rjob.base.thr_pts = thr_pts;
    rjob.base.thr_steps = thr_steps;
    rjob.base.thr_failed = thr_failed;
    rjob.base.thr_status = thr_status;
    aim_flow_becke_apply_sym_plan(&rjob.base, sym_plan);
    if (sym_plan && sym_plan->enabled && sym_plan->ray_ops) {
        rjob.base.rep_mult = sym_plan->ray_mult;
        rjob.base.rep_off = sym_plan->ray_off;
        rjob.base.rep_coset_ops = sym_plan->ray_ops;
    }
    rjob.rep_ang_n = rep_n;
    rjob.rep_ang_d3 = rep_d3;
    rjob.rep_ang_w = rep_w;
    rjob.rep_ang_rotate = rep_rot;
    rjob.ray_start = ray_start;
    rjob.n_mc = n_mc;
    rjob.n_rep_mc = n_rep_mc;
    rjob.rep_mc_sites = (sym_plan && sym_plan->enabled) ? sym_plan->mc_orb.rep_sites : NULL;
    rjob.mc_xyz = mc_xyz;
    rjob.rab = rab;
    rjob.aij = aij;
    rjob.has_micro = has_micro;
    rjob.n_micro = n_micro;
    rjob.micro_xyz = micro_xyz;
    rjob.n_panels = n_panels;
    rjob.nang = nang;
    rjob.rotate = rotate;
    rjob.ang_d3 = ang_d3;
    rjob.ang_w = ang_w;
    for (int32_t k = 0; k < AIM_BECKE_PANEL_NODES; ++k) {
        aim_quad_g7k15_node(k, &rjob.gl_x[k], &rjob.gl_w[k], NULL);
    }

    if (n_blocks > 0u) aim_parallel_for(ctx, (aim_int)n_blocks, aim_flow_becke_ray_worker, &rjob);

    memset(val_out, 0, (size_t)n_attractors * (size_t)AIM_BECKE_PROPERTIES * sizeof(double));
    memset(pts_out, 0, (size_t)n_attractors * sizeof(int64_t));
    memset(steps_out, 0, (size_t)n_attractors * sizeof(int64_t));
    *failed_out = 0;

    int32_t rc = AIM_OK;
    for (int32_t t = 0; t < n_threads; ++t) {
        if (thr_status[t] != AIM_OK && rc == AIM_OK) rc = thr_status[t];
        *failed_out += thr_failed[t];
        for (int32_t b = 0; b < n_attractors; ++b) {
            pts_out[b] += thr_pts[(size_t)t * (size_t)n_attractors + (size_t)b];     /* integers: any order */
            steps_out[b] += thr_steps[(size_t)t * (size_t)n_attractors + (size_t)b];
        }
    }
    aim_flow_becke_reduce_blocks(blk_val, n_blocks, n_attractors, val_out);
    for (int32_t r = 0; r < n_rep_mc; ++r) { free(own_d3[r]); free(own_w[r]); }
    free(rep_n); free(rep_d3); free(rep_w); free(rep_rot); free(ray_start); free(own_d3); free(own_w);
    free(ang_d3); free(ang_w);
    free(blk_val); free(thr_pts); free(thr_steps); free(thr_failed); free(thr_status);
    return rc;
}

static int32_t aim_flow_becke_score_basins(
    int32_t n_attractors, aim_basin_flow_result *basins_out,
    int32_t has_kinetic, double pop_tol, int32_t fine_th, int32_t fine_ph,
    int streams_complete, int32_t n_prev,
    const double * const *val_prev, const int64_t * const *pts_prev,
    const double *vf_all, const int64_t *pts_f, const int64_t *steps_f,
    int64_t failed_f)
{
    const int32_t n_props = has_kinetic ? AIM_FLOW_BASE_PROPERTIES : 4;
    int32_t n_unconv = 0;
    for (int32_t b = 0; b < n_attractors; ++b) {
        aim_basin_flow_result *r = &basins_out[b];
        const double *vf = &vf_all[(size_t)b * (size_t)AIM_BECKE_PROPERTIES];
        memset(r->estimated_error, 0, sizeof(r->estimated_error));
        memset(r->estimated_angular_error, 0, sizeof(r->estimated_angular_error));
        memset(r->estimated_radial_error, 0, sizeof(r->estimated_radial_error));
        int basin_sampled = pts_f[b] > 0;
        for (int32_t p = 0; p < n_prev; ++p) {
            if (pts_prev[p][b] == 0 && (r->nuclear_charge > 0.0 || fabs(vf[0]) > 0.1 * pop_tol)) {
                basin_sampled = 0;
            }
            const double *vc = &val_prev[p][(size_t)b * (size_t)AIM_BECKE_PROPERTIES];
            const double ratio = (pts_prev[p][b] > 0 && pts_f[b] > 0)
                ? ((double)pts_f[b] / (double)pts_prev[p][b]) : 0.0;
            const double inv_var_scale = 1.0 / sqrt(1.0 + ratio);
            for (int32_t m = 0; m < AIM_FLOW_BASE_PROPERTIES; ++m) {
                const double delta = fabs(vf[m] - vc[m]) * inv_var_scale;
                r->estimated_error[m] = isfinite(delta) ? fmax(r->estimated_error[m], delta) : INFINITY;
            }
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
        r->n_streams = pts_f[b];
        r->n_flow_steps = steps_f[b];
        r->n_failed_streams = (failed_f > INT32_MAX) ? INT32_MAX : (int32_t)failed_f;
        r->n_angular_patches = fine_th * fine_ph;
        double max_scaled_error = fabs(vf[AIM_BECKE_FLUX]) / fmax(1.0, vf[AIM_BECKE_FLUX_NORM]);
        for (int32_t m = 0; m < n_props; ++m) {
            const double scale = (m == 0) ? 1.0 : fmax(1.0, fabs(vf[m]));
            if (!isfinite(vf[m]) || !isfinite(r->estimated_error[m])) max_scaled_error = INFINITY;
            else max_scaled_error = fmax(max_scaled_error, r->estimated_error[m] / scale);
        }
        r->converged = streams_complete && basin_sampled && isfinite(vf[AIM_BECKE_FLUX]) &&
                       isfinite(vf[AIM_BECKE_FLUX_NORM]) && max_scaled_error <= pop_tol;
        r->status = r->converged ? AIM_OK : AIM_ERR_CONVERGE;
        if (!r->converged) ++n_unconv;
    }
    return n_unconv;
}

static int32_t aim_flow_build_becke_grid(
    const aim_ctx *ctx, int32_t n_mc, const double *mc_xyz, const double *rab, const double *aij,
    const aim_flow_becke_sym_plan *sym_plan,
    double rad_tol, int32_t ang_deg, int rotate,
    double **pts_xyz_out, double **pts_w_out, int32_t **pts_rep_out,
    size_t *n_pts_out, int32_t *n_ang_out)
{
    enum { AIM_BECKE_MAX_GRID_POINTS = 32 * 1024 * 1024 };
    if (n_mc < 1 || ang_deg < 3 || !mc_xyz || !pts_xyz_out || !pts_w_out || !n_pts_out)
        return AIM_ERR_ARG;
    const int32_t use_sym = (sym_plan && sym_plan->enabled);
    const int32_t n_rep_mc = use_sym ? sym_plan->n_rep_mc : n_mc;
    const int32_t max_rad_pan = aim_quad_ctx_max_radial_panels(ctx);
    const aim_quad_1d_opts rad_opts = {rad_tol, rad_tol, max_rad_pan, 12, 0, 0, NULL};
    int32_t n_r = 0, n_ang = 0;
    double *rad_r = NULL, *rad_w = NULL, *ang_d3 = NULL, *ang_w = NULL;
    int32_t rc = aim_quad_build_becke_rad_rule(
        ctx, AIM_QUAD_RAD_MK, 4.5, 100.0, 0, NULL, NULL, &rad_opts, &n_r, &rad_r, &rad_w, NULL);
    if (rc == AIM_OK && n_r > 0) {
        rc = aim_quad_s2_rule_for_degree(ang_deg, 0, &n_ang, &ang_d3, &ang_w);
    }
    if (rc != AIM_OK || n_r <= 0 || n_ang <= 0) {
        free(rad_r); free(rad_w); free(ang_d3); free(ang_w);
        return (rc == AIM_OK) ? AIM_ERR_CONVERGE : rc;
    }
    if (n_ang_out) *n_ang_out = n_ang;
    double *dist = (double *)malloc((size_t)n_mc * sizeof(double));
    double *pw = (double *)malloc((size_t)n_mc * sizeof(double));
    if (!dist || !pw) {
        free(rad_r); free(rad_w); free(ang_d3); free(ang_w); free(dist); free(pw);
        return AIM_ERR_NOMEM;
    }
    if ((size_t)n_rep_mc > SIZE_MAX / (3u * sizeof(double)) / (size_t)n_r / (size_t)n_ang) {
        free(rad_r); free(rad_w); free(ang_d3); free(ang_w); free(dist); free(pw);
        return AIM_ERR_RANGE;
    }
    const size_t cap = (size_t)n_rep_mc * (size_t)n_r * (size_t)n_ang;
    if (cap > AIM_BECKE_MAX_GRID_POINTS) {
        free(rad_r); free(rad_w); free(ang_d3); free(ang_w); free(dist); free(pw);
        return AIM_ERR_RANGE;
    }
    double *pts_xyz = (double *)malloc(cap * 3u * sizeof(double));
    double *pts_w = (double *)malloc(cap * sizeof(double));
    int32_t *pts_rep = (use_sym && pts_rep_out) ? (int32_t *)malloc(cap * sizeof(int32_t)) : NULL;
    if (!pts_xyz || !pts_w || (use_sym && pts_rep_out && !pts_rep)) {
        free(rad_r); free(rad_w); free(ang_d3); free(ang_w); free(dist); free(pw);
        free(pts_xyz); free(pts_w); free(pts_rep);
        return AIM_ERR_NOMEM;
    }
    size_t pos = 0u;
    for (int32_t rep_idx = 0; rep_idx < n_rep_mc; ++rep_idx) {
        const int32_t a = use_sym ? sym_plan->mc_orb.rep_sites[rep_idx] : rep_idx;
        const double *Ac = &mc_xyz[3 * a];
        for (int32_t ir = 0; ir < n_r; ++ir) {
            const double r = rad_r[ir];
            const double wr_s = rad_w[ir];
            for (int32_t ia = 0; ia < n_ang; ++ia) {
                const double x = r * ang_d3[3 * ia + 0];
                const double y = r * ang_d3[3 * ia + 1];
                const double z = r * ang_d3[3 * ia + 2];
                const double wa = ang_w[ia];
                /* Give the embedded rule a different polar axis: basin assignment is discontinuous at the IAS. */
                const double pt[3] = {Ac[0] + (rotate ? z : x), Ac[1] + (rotate ? x : y),
                                      Ac[2] + (rotate ? y : z)};
                const double wb = aim_flow_becke_weight(n_mc, mc_xyz, rab, aij, a, pt, dist, pw);
                if (wb > 1e-16) {
                    pts_xyz[3u * pos + 0u] = pt[0];
                    pts_xyz[3u * pos + 1u] = pt[1];
                    pts_xyz[3u * pos + 2u] = pt[2];
                    if (pts_rep) pts_rep[pos] = rep_idx;
                    pts_w[pos++] = wr_s * wa * wb;
                }
            }
        }
    }
    free(rad_r); free(rad_w); free(ang_d3); free(ang_w); free(dist); free(pw);
    *pts_xyz_out = pts_xyz;
    *pts_w_out = pts_w;
    if (pts_rep_out) *pts_rep_out = pts_rep;
    *n_pts_out = pos;
    return AIM_OK;
}

static int32_t aim_flow_scaled_grid_count(int32_t base, double scale, double axis_scale,
                                           int32_t minimum, int32_t maximum)
{
    const double scaled = (double)base * scale * axis_scale;
    if (!isfinite(scaled) || minimum < 1 || maximum < minimum) return 0;
    if (scaled <= (double)minimum) return minimum;
    if (scaled >= (double)maximum) return maximum;
    return (int32_t)llround(scaled);
}

static int32_t aim_flow_integrate_superbasins_becke(
    aim_ctx *ctx, const aim_wfn *wfn, const aim_density_source *source,
    const aim_basin_flow_options *options, int32_t n_attractors,
    aim_basin_flow_result *basins_out,
    const aim_cp *cps, int32_t n_cps, double rho_floor,
    const aim_sym_group *sym_grp_opt,
    aim_flow_sample_sink_fn sample_sink, void *sample_user, double scale_factor)
{
    if (!options || !isfinite(scale_factor) || !(scale_factor > 0.0)) return AIM_ERR_ARG;
    const int32_t n_centers = source ? source->n_centers : wfn->n_atoms;
    uint64_t cap = (uint64_t)n_centers + (uint64_t)n_attractors;
    if (cap > INT32_MAX / 3 || cap > SIZE_MAX / (3u * sizeof(double))) return AIM_ERR_RANGE;
    double *mc_xyz = (double *)malloc(3u * (size_t)cap * sizeof(double));
    double *micro_xyz = (double *)malloc(3u * (size_t)cap * sizeof(double));
    double *trap_center_xyz = (double *)calloc(3u * (size_t)n_attractors, sizeof(double));
    double *trap_radius = (double *)calloc((size_t)n_attractors, sizeof(double));
    double *cap_radius = (double *)calloc((size_t)n_attractors, sizeof(double));
    if (!mc_xyz || !micro_xyz || !trap_center_xyz || !trap_radius || !cap_radius) {
        free(mc_xyz); free(micro_xyz); free(trap_center_xyz); free(trap_radius); free(cap_radius);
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
        const double dup_tol = fmin(0.25, fmax(1e-4, 0.5 * basins_out[a].beta_radius));
        int dup = 0;
        for (int32_t c = 0; c < n_mc; ++c) {
            if (aim_flow_distance(axyz, &mc_xyz[3 * c]) <= dup_tol) { dup = 1; break; }
        }
        if (!dup) {
            memcpy(&mc_xyz[3 * n_mc], axyz, 3u * sizeof(double));
            ++n_mc;
        }
    }
    if (n_mc < 1) { free(mc_xyz); free(micro_xyz); free(trap_center_xyz); free(trap_radius); free(cap_radius); return AIM_ERR_ARG; }

    int has_micro = 0;
    int32_t n_micro = 0;
    for (int32_t a = 0; a < n_attractors; ++a) {
        if (basins_out[a].beta_radius < 0.05) {
            const double *axyz = basins_out[a].attractor_xyz;
            int dup_m = 0;
            for (int32_t m = 0; m < n_micro; ++m) {
                if (aim_flow_distance(axyz, &micro_xyz[3 * m]) <= 1e-4) { dup_m = 1; break; }
            }
            if (!dup_m) {
                memcpy(&micro_xyz[3 * n_micro], axyz, 3u * sizeof(double));
                ++n_micro;
            }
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
    for (int32_t c = 0; c < n_centers; ++c) {
        const double *cxyz = source ? &source->center_xyz[3 * c] : &wfn->atom_xyz[3 * c];
        int add_center_micro = 0;
        if (cps && n_cps > 0) {
            for (int32_t k = 0; k < n_cps; ++k) {
                if (cps[k].type == AIM_CP_ATTRACTOR) continue;
                if (aim_flow_distance(cps[k].xyz, cxyz) < 0.05) {
                    add_center_micro = 1;
                    break;
                }
            }
        }
        if (!add_center_micro && (source || (wfn->atomic_Z && wfn->atomic_Z[c] > 0.0))) {
            int found_att = 0;
            for (int32_t a = 0; a < n_attractors; ++a) {
                if (basins_out[a].atom_index == c) {
                    found_att = 1;
                    break;
                }
            }
            if (!found_att) add_center_micro = 1;
        }
        if (add_center_micro) {
            int dup_m = 0;
            for (int32_t m = 0; m < n_micro; ++m) {
                if (aim_flow_distance(cxyz, &micro_xyz[3 * m]) <= 1e-4) { dup_m = 1; break; }
            }
            if (!dup_m) {
                memcpy(&micro_xyz[3 * n_micro], cxyz, 3u * sizeof(double));
                ++n_micro;
            }
        }
    }
    has_micro = (n_micro > 0);

    if ((size_t)n_mc > SIZE_MAX / sizeof(double) / (size_t)n_mc) {
        free(mc_xyz); free(micro_xyz); free(trap_center_xyz); free(trap_radius); free(cap_radius);
        return AIM_ERR_RANGE;
    }
    for (int32_t a = 0; a < n_attractors; ++a) {
        const double *axyz = basins_out[a].attractor_xyz;
        double d_sad = DBL_MAX;
        if (cps && n_cps > 0) {
            for (int32_t k = 0; k < n_cps; ++k) {
                if (cps[k].type == AIM_CP_ATTRACTOR) continue;
                const double dk = aim_flow_distance(axyz, cps[k].xyz);
                if (dk < d_sad) d_sad = dk;
            }
        }
        for (int32_t b = 0; b < n_attractors; ++b) {
            if (b == a) continue;
            const double half_dab = 0.5 * aim_flow_distance(axyz, basins_out[b].attractor_xyz);
            if (half_dab < d_sad) d_sad = half_dab;
        }
        cap_radius[a] = (d_sad < DBL_MAX)
            ? fmin(basins_out[a].beta_radius, fmin(0.95, 0.72 * d_sad))
            : fmin(basins_out[a].beta_radius, 0.75);
    }
    double *rab = (double *)calloc((size_t)n_mc * (size_t)n_mc, sizeof(double));
    double *aij = (double *)calloc((size_t)n_mc * (size_t)n_mc, sizeof(double));
    if (!rab || !aij) {
        free(rab); free(aij); free(mc_xyz); free(micro_xyz); free(trap_center_xyz); free(trap_radius); free(cap_radius);
        return AIM_ERR_NOMEM;
    }
    for (int32_t i = 0; i < n_mc; ++i) {
        for (int32_t j = 0; j < n_mc; ++j) {
            if (i != j) rab[(size_t)i * (size_t)n_mc + (size_t)j] = aim_flow_distance(&mc_xyz[3 * i], &mc_xyz[3 * j]);
        }
    }
    if (cps && n_cps > 0 && n_mc > 1) {
        double *aij_exc = (double *)malloc((size_t)n_mc * (size_t)n_mc * sizeof(double));
        if (!aij_exc) {
            free(rab); free(aij); free(mc_xyz); free(micro_xyz); free(trap_center_xyz); free(trap_radius); free(cap_radius);
            return AIM_ERR_NOMEM;
        }
        for (size_t idx = 0u; idx < (size_t)n_mc * (size_t)n_mc; ++idx) aij_exc[idx] = DBL_MAX;
        for (int32_t k = 0; k < n_cps; ++k) {
            if (cps[k].type != AIM_CP_BOND) continue;
            enum { AIM_BCP_CAND = 8 };
            int32_t cand_id[AIM_BCP_CAND];
            double cand_d[AIM_BCP_CAND];
            int32_t n_cand = 0;
            for (int32_t c = 0; c < n_mc; ++c) {
                const double dc = aim_flow_distance(cps[k].xyz, &mc_xyz[3 * c]);
                if (n_cand == AIM_BCP_CAND && dc >= cand_d[AIM_BCP_CAND - 1]) continue;
                int32_t pos = (n_cand < AIM_BCP_CAND) ? n_cand++ : (AIM_BCP_CAND - 1);
                while (pos > 0 && dc < cand_d[pos - 1]) {
                    cand_id[pos] = cand_id[pos - 1];
                    cand_d[pos] = cand_d[pos - 1];
                    --pos;
                }
                cand_id[pos] = c;
                cand_d[pos] = dc;
            }
            int32_t bi = -1, bj = -1;
            double best_score = DBL_MAX, bdi = 0.0, bdj = 0.0, brij = 0.0;
            for (int32_t p = 0; p < n_cand; ++p) {
                const int32_t ci = cand_id[p];
                const double di = cand_d[p];
                const double vi[3] = {
                    mc_xyz[3 * ci + 0] - cps[k].xyz[0],
                    mc_xyz[3 * ci + 1] - cps[k].xyz[1],
                    mc_xyz[3 * ci + 2] - cps[k].xyz[2]};
                for (int32_t q = p + 1; q < n_cand; ++q) {
                    const int32_t cj = cand_id[q];
                    const double dj = cand_d[q];
                    const double rij = rab[(size_t)ci * (size_t)n_mc + (size_t)cj];
                    if (!(rij > 1e-6)) continue;
                    const double vj[3] = {
                        mc_xyz[3 * cj + 0] - cps[k].xyz[0],
                        mc_xyz[3 * cj + 1] - cps[k].xyz[1],
                        mc_xyz[3 * cj + 2] - cps[k].xyz[2]};
                    const double dot_ij = vi[0] * vj[0] + vi[1] * vj[1] + vi[2] * vj[2];
                    if (dot_ij >= -0.25 * di * dj) continue;
                    const double exc = di + dj - rij;
                    if (exc > 0.25 * rij) continue;
                    if (exc < best_score) {
                        best_score = exc;
                        bi = ci;
                        bj = cj;
                        bdi = di;
                        bdj = dj;
                        brij = rij;
                    }
                }
            }
            if (bi >= 0 && bj >= 0 && best_score < aij_exc[(size_t)bi * (size_t)n_mc + (size_t)bj]) {
                const double mu0 = (bdi - bdj) / brij;
                const double denom = fmax(1.0 - mu0 * mu0, 1e-6);
                double a_val = -mu0 / denom;
                if (a_val > 0.45) a_val = 0.45;
                else if (a_val < -0.45) a_val = -0.45;
                aij[(size_t)bi * (size_t)n_mc + (size_t)bj] = a_val;
                aij[(size_t)bj * (size_t)n_mc + (size_t)bi] = -a_val;
                aij_exc[(size_t)bi * (size_t)n_mc + (size_t)bj] = best_score;
                aij_exc[(size_t)bj * (size_t)n_mc + (size_t)bi] = best_score;
            }
        }
        free(aij_exc);
    }

    int32_t n_threads = ctx ? aim_ctx_num_threads(ctx) : 1;
    if (n_threads < 1) n_threads = 1;
    if ((size_t)n_threads > SIZE_MAX / (AIM_BECKE_PROPERTIES * sizeof(double)) / (size_t)n_attractors ||
        (sample_sink && (size_t)n_attractors > SIZE_MAX / (AIM_BECKE_BATCH * 3u * sizeof(double)))) {
        free(rab); free(aij); free(mc_xyz); free(micro_xyz); free(trap_center_xyz); free(trap_radius); free(cap_radius);
        return AIM_ERR_RANGE;
    }

    const int32_t has_kinetic = !source || (ctx && ctx->kinetic_eval);
    const double eff_rho_floor = (isfinite(rho_floor) && rho_floor > 0.0) ? rho_floor : 1e-5;
    const double angular_scale = sqrt(scale_factor);
    int32_t build_rc = AIM_OK;
    aim_flow_becke_sym_plan sym_plan;
    aim_flow_becke_sym_plan_init(ctx, &sym_plan, sym_grp_opt, n_mc, mc_xyz, aij, n_attractors, basins_out);

    aim_report_progress(ctx, "basins", 0.05, 0, n_attractors, "Becke superbasin quadrature");

    if (n_attractors == 1) {
        double *val_lvl[2] = {NULL, NULL};
        int64_t *pts_lvl[2] = {NULL, NULL};
        int64_t *steps_lvl[2] = {NULL, NULL};
        int64_t failed_lvl[2] = {0, 0};
        for (int lvl = 0; lvl < 2; ++lvl) {
            val_lvl[lvl] = (double *)calloc((size_t)n_attractors * (size_t)AIM_BECKE_PROPERTIES, sizeof(double));
            pts_lvl[lvl] = (int64_t *)calloc((size_t)n_attractors, sizeof(int64_t));
            steps_lvl[lvl] = (int64_t *)calloc((size_t)n_attractors, sizeof(int64_t));
            if (!val_lvl[lvl] || !pts_lvl[lvl] || !steps_lvl[lvl]) {
                for (int k = 0; k <= lvl; ++k) { free(val_lvl[k]); free(pts_lvl[k]); free(steps_lvl[k]); }
                aim_flow_becke_sym_plan_free(&sym_plan);
                free(rab); free(aij); free(mc_xyz); free(micro_xyz); free(trap_center_xyz); free(trap_radius); free(cap_radius);
                return AIM_ERR_NOMEM;
            }
        }
        const int32_t base_th = (options->population_tolerance >= 1e-3) ? 16 : 24;
        const int32_t fine_th = aim_flow_scaled_grid_count(base_th, angular_scale, 1.0, 8, 64);
        const int32_t coarse_th = aim_flow_scaled_grid_count(12, angular_scale, 1.0, 8, 32);
        if (fine_th < 1 || coarse_th < 1) {
            for (int lvl = 0; lvl < 2; ++lvl) { free(val_lvl[lvl]); free(pts_lvl[lvl]); free(steps_lvl[lvl]); }
            aim_flow_becke_sym_plan_free(&sym_plan);
            free(rab); free(aij); free(mc_xyz); free(micro_xyz); free(trap_center_xyz); free(trap_radius); free(cap_radius);
            return AIM_ERR_RANGE;
        }
        const double fine_rad_tol = fmax(1e-7, fmin(1e-5, 0.5 * options->population_tolerance) / fmax(1.0, scale_factor));
        const double coarse_rad_tol = fmax(1e-5, fmin(1e-3, 10.0 * options->population_tolerance) / fmax(1.0, scale_factor));
        int32_t fine_n_ang = 0;

        for (int lvl = 0; lvl < 2; ++lvl) {
            double *pts_xyz = NULL, *pts_w = NULL;
            int32_t *pts_rep = NULL;
            size_t n_pts = 0u;
            int32_t lvl_n_ang = 0;
            build_rc = aim_flow_build_becke_grid(
                ctx, n_mc, mc_xyz, rab, aij, &sym_plan,
                lvl == 1 ? fine_rad_tol : coarse_rad_tol,
                2 * (lvl == 1 ? fine_th : coarse_th),
                0, &pts_xyz, &pts_w, &pts_rep, &n_pts, &lvl_n_ang);
            if (build_rc != AIM_OK) break;
            if (lvl == 1) fine_n_ang = lvl_n_ang;

            const size_t grid_block = aim_flow_becke_block_size(n_pts);
            const size_t grid_blocks = aim_flow_becke_block_count(n_pts, grid_block);
            double *blk_val = (grid_blocks <= SIZE_MAX / ((size_t)n_attractors * (size_t)AIM_BECKE_PROPERTIES * sizeof(double)))
                ? (double *)calloc((grid_blocks > 0u ? grid_blocks : 1u) * (size_t)n_attractors * (size_t)AIM_BECKE_PROPERTIES,
                                   sizeof(double))
                : NULL;
            int64_t *thr_pts = (int64_t *)calloc((size_t)n_threads * (size_t)n_attractors, sizeof(int64_t));
            int64_t *thr_steps = (int64_t *)calloc((size_t)n_threads * (size_t)n_attractors, sizeof(int64_t));
            int64_t *thr_failed = (int64_t *)calloc((size_t)n_threads, sizeof(int64_t));
            int32_t *thr_status = (int32_t *)calloc((size_t)n_threads, sizeof(int32_t));
            /* the samples of the level that the sink takes are buffered by block and delivered in block order */
            aim_flow_sink_buf gbuf = {0};
            const int32_t via_buf = (lvl == 1 && sample_sink != NULL) ? 1 : 0;
            if (via_buf) {
                gbuf.n_threads = n_threads;
                gbuf.buckets = (aim_flow_sink_buf_bucket *)calloc((size_t)n_threads, sizeof(aim_flow_sink_buf_bucket));
            }
            if (!blk_val || !thr_pts || !thr_steps || !thr_failed || !thr_status || (via_buf && !gbuf.buckets) ||
                (via_buf && aim_flow_sink_buf_blocks_prepare(&gbuf, grid_blocks) != AIM_OK)) {
                aim_flow_sink_buf_free(&gbuf);
                free(blk_val); free(thr_pts); free(thr_steps); free(thr_failed); free(thr_status);
                free(pts_xyz); free(pts_w); free(pts_rep);
                build_rc = AIM_ERR_NOMEM;
                break;
            }

            aim_flow_becke_job job;
            memset(&job, 0, sizeof(job));
            job.wfn = wfn;
            job.source = source;
            if (ctx && (!source || source != &ctx->guide)) {
                job.kinetic_eval = ctx->kinetic_eval;
                job.kinetic_user = ctx->kinetic_user;
                job.kinetic_n_scratch = ctx->kinetic_n_scratch;
            }
            job.n_attractors = n_attractors;
            job.basins = basins_out;
            job.trap_center_xyz = trap_center_xyz;
            job.trap_radius = trap_radius;
            job.cap_radius = cap_radius;
            job.pts_xyz = pts_xyz;
            job.pts_w = pts_w;
            job.pts_rep_idx = pts_rep;
            job.n_pts = n_pts;
            job.cutoff = options->density_cutoff;
            job.rho_floor = eff_rho_floor;
            job.check_flux = 0;
            job.emit_samples = via_buf;
            job.sample_sink = via_buf ? aim_flow_sink_buf_cb : NULL;
            job.sample_user = via_buf ? (void *)&gbuf : NULL;
            job.n_threads = n_threads;
            job.blk_val = blk_val;
            job.block_size = grid_block;
            job.block_tag = via_buf ? gbuf.cur_block : NULL;
            job.thr_pts = thr_pts;
            job.thr_steps = thr_steps;
            job.thr_failed = thr_failed;
            job.thr_status = thr_status;
            aim_flow_becke_apply_sym_plan(&job, &sym_plan);

            if (grid_blocks > 0u) aim_parallel_for(ctx, (aim_int)grid_blocks, aim_flow_becke_worker, &job);

            for (int32_t t = 0; t < n_threads; ++t) {
                if (thr_status[t] != AIM_OK && build_rc == AIM_OK) build_rc = thr_status[t];
                failed_lvl[lvl] += thr_failed[t];
                for (int32_t b = 0; b < n_attractors; ++b) {
                    pts_lvl[lvl][b] += thr_pts[(size_t)t * (size_t)n_attractors + (size_t)b];   /* integers: any order */
                    steps_lvl[lvl][b] += thr_steps[(size_t)t * (size_t)n_attractors + (size_t)b];
                }
            }
            aim_flow_becke_reduce_blocks(blk_val, grid_blocks, n_attractors, val_lvl[lvl]);
            if (via_buf) {
                if (build_rc == AIM_OK) {
                    const int32_t frc = aim_flow_sink_buf_flush(&gbuf, sample_sink, sample_user);
                    if (frc != AIM_OK) build_rc = frc;
                }
                aim_flow_sink_buf_free(&gbuf);
            }
            free(blk_val); free(thr_pts); free(thr_steps); free(thr_failed); free(thr_status);
            free(pts_xyz); free(pts_w); free(pts_rep);
            if (build_rc != AIM_OK) break;
        }
        if (build_rc == AIM_OK && failed_lvl[1] > INT32_MAX) build_rc = AIM_ERR_RANGE;
        if (build_rc == AIM_OK) {
            const double *v_prev[1] = {val_lvl[0]};
            const int64_t *p_prev[1] = {pts_lvl[0]};
            const int streams_complete = (failed_lvl[0] == 0 && failed_lvl[1] == 0);
            (void)aim_flow_becke_score_basins(
                n_attractors, basins_out, has_kinetic, options->population_tolerance,
                fine_n_ang, 1, streams_complete, 1, v_prev, p_prev,
                val_lvl[1], pts_lvl[1], steps_lvl[1], failed_lvl[1]);
        }
        for (int lvl = 0; lvl < 2; ++lvl) { free(val_lvl[lvl]); free(pts_lvl[lvl]); free(steps_lvl[lvl]); }
    } else {
        const size_t n_val = (size_t)n_attractors * (size_t)AIM_BECKE_PROPERTIES;
        double *vc0 = (double *)calloc(n_val, sizeof(double));
        double *vc1 = (double *)calloc(n_val, sizeof(double));
        double *vf = (double *)calloc(n_val, sizeof(double));
        double *v_next = (double *)calloc(n_val, sizeof(double));
        int64_t *pts_c0 = (int64_t *)calloc((size_t)n_attractors, sizeof(int64_t));
        int64_t *pts_c1 = (int64_t *)calloc((size_t)n_attractors, sizeof(int64_t));
        int64_t *pts_f = (int64_t *)calloc((size_t)n_attractors, sizeof(int64_t));
        int64_t *pts_next = (int64_t *)calloc((size_t)n_attractors, sizeof(int64_t));
        int64_t *steps_tmp = (int64_t *)calloc((size_t)n_attractors, sizeof(int64_t));
        int64_t *steps_f = (int64_t *)calloc((size_t)n_attractors, sizeof(int64_t));
        int64_t *steps_next = (int64_t *)calloc((size_t)n_attractors, sizeof(int64_t));
        aim_flow_sink_buf bbuf = {0};
        if (sample_sink != NULL) {
            bbuf.n_threads = n_threads;
            bbuf.buckets = (aim_flow_sink_buf_bucket *)calloc((size_t)n_threads, sizeof(aim_flow_sink_buf_bucket));
        }
        if (!vc0 || !vc1 || !vf || !v_next || !pts_c0 || !pts_c1 || !pts_f || !pts_next ||
            !steps_tmp || !steps_f || !steps_next || (sample_sink != NULL && !bbuf.buckets)) {
            free(vc0); free(vc1); free(vf); free(v_next);
            free(pts_c0); free(pts_c1); free(pts_f); free(pts_next);
            free(steps_tmp); free(steps_f); free(steps_next);
            aim_flow_sink_buf_free(&bbuf);
            aim_flow_becke_sym_plan_free(&sym_plan);
            free(rab); free(aij); free(mc_xyz); free(micro_xyz); free(trap_center_xyz); free(trap_radius); free(cap_radius);
            return AIM_ERR_NOMEM;
        }

        const int32_t base_pan = (has_micro || options->population_tolerance < 1e-3) ? 16 : 12;
        const int32_t base_th = (options->population_tolerance >= 1e-3) ? 16 : 24;
        const int32_t c_base_pan = (options->population_tolerance >= 1e-3) ? 10 : 12;
        const int32_t c_base_th = (options->population_tolerance >= 1e-3) ? 12 : 18;
        const int32_t coarse_pan = aim_flow_scaled_grid_count(c_base_pan, scale_factor, 1.0, 6, 48);
        const int32_t coarse_th = aim_flow_scaled_grid_count(c_base_th, angular_scale, 1.0, 8, 48);
        int32_t cur_pan = aim_flow_scaled_grid_count(base_pan, scale_factor, 1.0, 8, 64);
        int32_t cur_th = aim_flow_scaled_grid_count(base_th, angular_scale, 1.0, 8, 64);

        if (coarse_pan < 1 || coarse_th < 1 || cur_pan < 1 || cur_th < 1) {
            build_rc = AIM_ERR_RANGE;
        } else {
            aim_flow_sample_sink_fn eff_sink = sample_sink ? aim_flow_sink_buf_cb : NULL;
            void *eff_user = sample_sink ? (void *)&bbuf : NULL;
            int64_t f0 = 0, f1 = 0, ff = 0;
            int32_t nang_f = 0;

            build_rc = aim_flow_run_becke_rays(
                ctx, wfn, source, n_attractors, basins_out, trap_center_xyz, trap_radius, cap_radius,
                n_mc, mc_xyz, rab, aij, &sym_plan, has_micro, n_micro, micro_xyz,
                coarse_pan, 2 * coarse_th, 0,
                options->density_cutoff, eff_rho_floor, 0, NULL, NULL, NULL, n_threads,
                vc0, pts_c0, steps_tmp, &f0, NULL);
            if (build_rc == AIM_OK) {
                build_rc = aim_flow_run_becke_rays(
                    ctx, wfn, source, n_attractors, basins_out, trap_center_xyz, trap_radius, cap_radius,
                    n_mc, mc_xyz, rab, aij, &sym_plan, has_micro, n_micro, micro_xyz,
                    cur_pan, 2 * cur_th, 1,
                    options->density_cutoff, eff_rho_floor, 0, NULL, NULL, NULL, n_threads,
                    vc1, pts_c1, steps_tmp, &f1, NULL);
            }
            if (build_rc == AIM_OK) {
                build_rc = aim_flow_run_becke_rays(
                    ctx, wfn, source, n_attractors, basins_out, trap_center_xyz, trap_radius, cap_radius,
                    n_mc, mc_xyz, rab, aij, &sym_plan, has_micro, n_micro, micro_xyz,
                    cur_pan, 2 * cur_th, 0,
                    options->density_cutoff, eff_rho_floor, 1, eff_sink, eff_user, &bbuf, n_threads,
                    vf, pts_f, steps_f, &ff, &nang_f);
            }
            if (build_rc == AIM_OK && ff > INT32_MAX) build_rc = AIM_ERR_RANGE;
            if (build_rc == AIM_OK) {
                aim_report_progress(ctx, "basins", 0.45, 0, n_attractors, "scoring superbasin quadrature");
                int streams_complete = (f0 == 0 && f1 == 0 && ff == 0);
                const double *v_prev[2] = {vc0, vc1};
                const int64_t *p_prev[2] = {pts_c0, pts_c1};
                int32_t n_unconv = aim_flow_becke_score_basins(
                    n_attractors, basins_out, has_kinetic, options->population_tolerance,
                    nang_f, 1, streams_complete, 2, v_prev, p_prev,
                    vf, pts_f, steps_f, ff);
                int64_t prev_ff = ff;

                for (int step = 0;
                     step < 3 && build_rc == AIM_OK && streams_complete &&
                     options->population_tolerance < 1e-3 && n_unconv > 0;
                     ++step) {
                    aim_report_progress(ctx, "basins", 0.5 + 0.15 * (double)step, step + 1, 3,
                                        "refining superbasins");
                    const int32_t tgt_pan = (step == 0) ? 20 : ((step == 1) ? 24 : 28);
                    const int32_t tgt_th = (step == 0) ? 34 : ((step == 1) ? 46 : 58);
                    const int32_t d_th = (step == 0) ? 6 : 8;
                    const int32_t min_pan = (cur_pan + 2 <= 64) ? (cur_pan + 2) : 64;
                    const int32_t min_th = (cur_th + d_th <= 64) ? (cur_th + d_th) : 64;
                    const int32_t next_pan = aim_flow_scaled_grid_count(tgt_pan, scale_factor, 1.0, min_pan, 64);
                    int32_t next_th = aim_flow_scaled_grid_count(tgt_th, angular_scale, 1.0, min_th, 64);
                    if (next_pan < 1 || next_th < 1) { build_rc = AIM_ERR_RANGE; break; }
                    while (next_th > cur_th) {
                        const int32_t next_leb = aim_lebedev_select_for_degree(2 * next_th, 1);
                        const uint64_t pts_est = (uint64_t)n_mc * (uint64_t)next_pan *
                                                 (uint64_t)AIM_BECKE_PANEL_NODES *
                                                 (uint64_t)next_leb;
                        if (pts_est <= 24000000ULL) break;
                        --next_th;
                    }
                    if (next_th <= cur_th && next_pan <= cur_pan) break;

                    memcpy(vc0, vf, n_val * sizeof(double));
                    memcpy(pts_c0, pts_f, (size_t)n_attractors * sizeof(int64_t));
                    f1 = 0; ff = 0;
                    build_rc = aim_flow_run_becke_rays(
                        ctx, wfn, source, n_attractors, basins_out, trap_center_xyz, trap_radius, cap_radius,
                        n_mc, mc_xyz, rab, aij, &sym_plan, has_micro, n_micro, micro_xyz,
                        next_pan, 2 * next_th, 1,
                        options->density_cutoff, eff_rho_floor, 0, NULL, NULL, NULL, n_threads,
                        vc1, pts_c1, steps_tmp, &f1, NULL);
                    if (build_rc != AIM_OK) break;

                    aim_flow_sink_buf_clear(&bbuf);
                    build_rc = aim_flow_run_becke_rays(
                        ctx, wfn, source, n_attractors, basins_out, trap_center_xyz, trap_radius, cap_radius,
                        n_mc, mc_xyz, rab, aij, &sym_plan, has_micro, n_micro, micro_xyz,
                        next_pan, 2 * next_th, 0,
                        options->density_cutoff, eff_rho_floor, 1, eff_sink, eff_user, &bbuf, n_threads,
                        v_next, pts_next, steps_next, &ff, &nang_f);
                    if (build_rc != AIM_OK) break;
                    if (ff > INT32_MAX) { build_rc = AIM_ERR_RANGE; break; }

                    streams_complete = (prev_ff == 0 && f1 == 0 && ff == 0);
                    cur_pan = next_pan;
                    cur_th = next_th;
                    memcpy(vf, v_next, n_val * sizeof(double));
                    memcpy(pts_f, pts_next, (size_t)n_attractors * sizeof(int64_t));
                    memcpy(steps_f, steps_next, (size_t)n_attractors * sizeof(int64_t));
                    prev_ff = ff;
                    n_unconv = aim_flow_becke_score_basins(
                        n_attractors, basins_out, has_kinetic, options->population_tolerance,
                        nang_f, 1, streams_complete, 2, v_prev, p_prev,
                        vf, pts_f, steps_f, ff);
                }
            }
            if (build_rc == AIM_OK && bbuf.buckets != NULL) {
                build_rc = aim_flow_sink_buf_flush(&bbuf, sample_sink, sample_user);
            }
        }
        aim_flow_sink_buf_free(&bbuf);
        free(vc0); free(vc1); free(vf); free(v_next);
        free(pts_c0); free(pts_c1); free(pts_f); free(pts_next);
        free(steps_tmp); free(steps_f); free(steps_next);
    }

    aim_flow_becke_sym_plan_free(&sym_plan);
    free(rab); free(aij); free(mc_xyz); free(micro_xyz); free(trap_center_xyz); free(trap_radius); free(cap_radius);
    if (build_rc == AIM_OK) {
        aim_report_progress(ctx, "basins", 1.0, n_attractors, n_attractors, "basins finished");
    }
    return build_rc;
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
        }
    }
}

/* The populations of the basins add up to the integral of the density. The reported errors are estimates over the streams that
 * completed: they do not see a part of the angular domain that no node of either rule samples, so a flow can claim every basin
 * to within its tolerance and miss 6e-5 electrons (lithium hydride with a maximum in its tail: the basin of the hydrogen, at the
 * default tolerance, claimed 5e-7 and lacked 5.3e-5). The deficit of the sum is a measurement that the estimates do not make.
 * When the wavefunction has a known integral of the density (norm_known), a sum that misses it by more than the reported errors, the
 * tolerance, and the density below the cutoff (about 1e4 electrons for each unit of it, a molecule of a few hundred bohr^3 of
 * tail) cannot be right whatever the estimates say, and no basin may be reported converged: the deficit cannot be given to one.
 * A wavefunction with no checked overlap norm (raw primitives, a cartoon), one with core densities, and a source have no
 * integral to close to. Returns 1 when the closure fails. */
static int aim_flow_closure_fails(const aim_wfn *wfn, const aim_basin_flow_result *basins, int32_t n,
                                  const aim_basin_flow_options *options, double sum_N)
{
    if (!wfn || n < 1 || !wfn->norm_known || wfn->norm_nelec != wfn->nelec || wfn->n_edf != 0 || !isfinite(wfn->norm_n) ||
        !isfinite(sum_N)) return 0;
    double allowed = options->population_tolerance + 1e4 * options->density_cutoff + 1e-9 * fmax(1.0, wfn->norm_n);
    for (int32_t a = 0; a < n; ++a) {
        if (!isfinite(basins[a].estimated_error[0])) return 0;
        allowed += basins[a].estimated_error[0];
    }
    return fabs(sum_N - wfn->norm_n) > allowed;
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
                                                        void *sample_user,
                                                        double becke_scale_factor,
                                                        aim_flow_sink_contract *contract,
                                                        aim_flow_scalar_bie_control *scalar_bie,
                                                        const aim_flow_bounded_source *bounded_source)
{
    if (n_unique_computed_out) *n_unique_computed_out = 0;
    if (contract) {
        contract->map_valid = 0;
        contract->n_basins = 0;
        contract->n_computed = 0;
    }
    /* a sink that folds takes sector samples once; only a sink can fold */
    const int32_t fold_enabled = (contract && contract->sector_folded && sample_sink) ? 1 : 0;
    const double use_becke_scale = (ctx && aim_ctx_param_is_set_key(ctx, "basin.scale_factor") && becke_scale_factor == 1.0)
        ? aim_ctx_param_f64_or(ctx, "basin.scale_factor", becke_scale_factor) : becke_scale_factor;
    if ((sym_mode != AIM_SYM_C1 && sym_mode != AIM_SYM_MAXIMAL) ||
        !isfinite(use_becke_scale) || !(use_becke_scale > 0.0)) return AIM_ERR_ARG;
    const int32_t sym_mode_use = (aim_sym_mode(ctx) != AIM_SYM_MODE_AUTO) ? AIM_SYM_C1 : sym_mode;
    if ((!wfn && !source) || (wfn && source) || max_basins < 1 || !basins_out || !report) return AIM_ERR_ARG;
    const int32_t scalar_bie_enabled = scalar_bie && scalar_bie->enabled ? (scalar_bie->close_exterior ? 2 : 1) : 0;
    if (scalar_bie && (scalar_bie->enabled < 0 || scalar_bie->enabled > 1)) return AIM_ERR_ARG;
    if (scalar_bie_enabled && (!wfn || source || !scalar_bie->basins || scalar_bie->capacity < max_basins ||
        !(scalar_bie->absolute_tolerance > 0.0) || !isfinite(scalar_bie->absolute_tolerance) ||
        !aim_all_finite(scalar_bie->tail_origin, 3) ||
        !(scalar_bie->tail_radius > 0.0) || !isfinite(scalar_bie->tail_radius) ||
        scalar_bie->outer_field_abs_bound < 0.0)) {
        return AIM_ERR_ARG;
    }
    if (scalar_bie_enabled && (wfn->pair_unavailable || wfn->wfx_is_spinor || wfn->herm_dirty ||
        wfn->n_edf != 0 || wfn->xc_trunc_residual != 0.0 || wfn->n_hcenters < 0 ||
        (wfn->n_hcenters > 0 && (!wfn->hcenters || !wfn->herm_coeffs)) ||
        (wfn->nelec != 0.0 && wfn->n_hcenters == 0))) return AIM_ERR_UNSUPPORTED;
    const int32_t n_centers = source ? source->n_centers : wfn->n_atoms;
    if (n_centers < 1) return AIM_ERR_ARG;
    if (source && (!source->eval || !source->center_xyz || source->n_scratch < 0)) return AIM_ERR_ARG;
    if (source && (uint64_t)source->n_scratch > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    memset(report, 0, sizeof(*report));
    report->n_electrons = source ? NAN : wfn->nelec;
    if (scalar_bie_enabled) {
        for (int32_t a = 0; a < max_basins; ++a) {
            scalar_bie->basins[a] = (aim_flow_scalar_bie_result){
                .finite_volume = NAN, .tail_radius = scalar_bie->tail_radius,
                .radial_error_estimate = NAN, .angular_error_estimate = NAN,
                .trajectory_error_estimate = NAN, .tail_abs_bound = INFINITY,
                .total_error_estimate = INFINITY, .finite_converged = 0,
                .tail_covered = 0, .converged = 0, .status = AIM_ERR_CONVERGE
            };
            memcpy(scalar_bie->basins[a].tail_origin, scalar_bie->tail_origin,
                   sizeof(scalar_bie->basins[a].tail_origin));
        }
    }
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
    int32_t angular_cap_explicit = 0;
    int32_t ctx_angular_cap_explicit = 0;
    if (flow_options) {
        if (flow_options->density_cutoff > 0.0) options.density_cutoff = flow_options->density_cutoff;
        if (flow_options->flow_step_tolerance > 0.0) {
            options.flow_step_tolerance = flow_options->flow_step_tolerance;
            step_tol_set = 1;
        }
        if (flow_options->population_tolerance > 0.0) options.population_tolerance = flow_options->population_tolerance;
        if (flow_options->max_angular_patches > 0) {
            options.max_angular_patches = flow_options->max_angular_patches;
            angular_cap_explicit = 1;
        }
        if (flow_options->max_radial_panels > 0) options.max_radial_panels = flow_options->max_radial_panels;
    }
    if (ctx && aim_ctx_param_is_set_key(ctx, "basin.density_cutoff")) {
        options.density_cutoff = aim_ctx_param_f64_or(ctx, "basin.density_cutoff", options.density_cutoff);
    }
    if (ctx && aim_ctx_param_is_set_key(ctx, "basin.flow_step_tol")) {
        options.flow_step_tolerance = aim_ctx_param_f64_or(ctx, "basin.flow_step_tol", options.flow_step_tolerance);
        step_tol_set = 1;
    }
    if (ctx && aim_ctx_param_is_set_key(ctx, "basin.population_tolerance")) {
        options.population_tolerance = aim_ctx_param_f64_or(ctx, "basin.population_tolerance", options.population_tolerance);
    }
    if (ctx && aim_ctx_param_is_set_key(ctx, "basin.max_angular_patches")) {
        options.max_angular_patches = (int32_t)aim_ctx_param_i64_or(ctx, "basin.max_angular_patches", options.max_angular_patches);
        angular_cap_explicit = 1;
        ctx_angular_cap_explicit = 1;
    }
    if (ctx && aim_ctx_param_is_set_key(ctx, "basin.max_radial_panels")) {
        options.max_radial_panels = (int32_t)aim_ctx_param_i64_or(ctx, "basin.max_radial_panels", options.max_radial_panels);
    }
    if (use_becke_scale != 1.0 && !aim_ctx_param_is_set_key(ctx, "basin.max_angular_patches") &&
        (!flow_options || flow_options->max_angular_patches <= 0)) {
        int32_t scaled_ap = (int32_t)llround((double)options.max_angular_patches * use_becke_scale);
        if (scaled_ap < 4) scaled_ap = 4;
        if (scaled_ap > 1048576) scaled_ap = 1048576;
        options.max_angular_patches = scaled_ap;
    }
    if (use_becke_scale != 1.0 && !aim_ctx_param_is_set_key(ctx, "basin.max_radial_panels") &&
        (!flow_options || flow_options->max_radial_panels <= 0)) {
        int32_t scaled_rp = (int32_t)llround((double)options.max_radial_panels * use_becke_scale);
        if (scaled_rp < 4) scaled_rp = 4;
        if (scaled_rp > 1048576) scaled_rp = 1048576;
        options.max_radial_panels = scaled_rp;
    }
    if (options.max_angular_patches < 4 || options.max_angular_patches > 1048576 ||
        options.max_radial_panels < 4 || options.max_radial_panels > 1048576 ||
        !isfinite(options.density_cutoff) || !isfinite(options.flow_step_tolerance) ||
        !isfinite(options.population_tolerance)) return AIM_ERR_ARG;
    if (!step_tol_set && options.population_tolerance > 5e-5) {
        options.flow_step_tolerance = fmax(2e-8, fmin(1e-5, 2e-3 * (options.population_tolerance - 5e-5) + 2e-8));
    }
    if (!(options.density_cutoff > 0.0) || !(options.flow_step_tolerance > 0.0) ||
        !(options.population_tolerance > 0.0)) return AIM_ERR_ARG;
    const aim_basin_flow_options closure_options = options;
    const int normal_retry_available = (wfn != NULL || source != NULL) && !ctx_angular_cap_explicit &&
                                       options.max_angular_patches > 0 && options.max_angular_patches < 2048;
    int32_t max_angular_cap_used = options.max_angular_patches;
    if (n_centers > (INT32_MAX - 4096) / 64) return AIM_ERR_RANGE;
    int32_t max_cps = 4096 + 64 * n_centers;
    if (ctx && aim_ctx_param_is_set_key(ctx, "cp.max_cps")) {
        int32_t pcap = (int32_t)aim_ctx_param_i64_or(ctx, "cp.max_cps", 0);
        if (pcap > 0) max_cps = pcap;
    }
    if ((size_t)max_cps > SIZE_MAX / sizeof(aim_cp) || max_cps > INT32_MAX / 3) return AIM_ERR_RANGE;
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
    if (source && bounded_source) {
        search_status = aim_search_critical_points_bounded_source(
            ctx, bounded_source->base, bounded_source->lo, bounded_source->hi,
            cp_options, max_cps, cps, &report->search);
    } else if (source && ctx && ctx->has_guide && ctx->guide.eval) {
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
    int32_t *fold_used = (int32_t *)malloc((size_t)n_attractors * sizeof(*fold_used));
    if (!representative || !operation_index || !fold_used) {
        free(representative); free(operation_index); free(fold_used);
        free(cps); free(order); free(nucleus); free(beta); free(direction);
        return AIM_ERR_NOMEM;
    }
    for (int32_t a = 0; a < n_attractors; ++a) fold_used[a] = 1;
    int32_t n_orbit_representatives = n_attractors;
    int symmetry_enabled = 0;
    aim_sym_group sym_grp;
    memset(&sym_grp, 0, sizeof(sym_grp));
    int32_t orbit_status = aim_flow_general_orbits(
        ctx, wfn, source, cps, order, nucleus, n_attractors,
        sym_mode_use == AIM_SYM_MAXIMAL, &sym_grp,
        representative, operation_index,
        &n_orbit_representatives, &symmetry_enabled);
    if (orbit_status != AIM_OK) {
        aim_sym_group_free(&sym_grp);
        free(representative); free(operation_index); free(fold_used);
        free(cps); free(order); free(nucleus); free(beta); free(direction);
        return orbit_status;
    }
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
    /* A degenerate saddle can lie on the interatomic surface of a diatomic
     * with two regular nuclear attractors. Resolve its flow streams first. */
    const int nuclear_pair = n_centers == 2 && n_attractors == 2 && report->n_nuclear == 2;
    const int is_cartoon_wfn = (wfn && wfn->n_no == 1 && wfn->no_occ && wfn->no_occ[0] == 0.0 && wfn->n_edf > 0);
    int use_becke_super = ((is_cartoon_wfn ||
                           ((report->n_nuclei_without_attractor > 0 || has_micro_shell ||
                             (has_degen_surface && !nuclear_pair)) &&
                            report->search.euler == 1)) &&
                           (report->status_flags & non_conv_fatal) == 0);
    if (scalar_bie_enabled) use_becke_super = 0;
    const double search_rho_floor = (report->search.rho_floor > 0.0)
        ? report->search.rho_floor
        : ((cp_options && cp_options->rho_floor > 0.0) ? cp_options->rho_floor : 1e-5);
    /* The partition takes the symmetry only where its cells are not thin: a density-fitted cartoon, which is smooth, with every
     * nucleus on an attractor and no micro-shell. The cells of a nucleus without an attractor, of a micro-shell, and of the
     * basins that the zero-flux flow could not finish are the cells where a product rule on a wedge can miss a thin basin
     * that the Lebedev rule of the whole sphere samples: toy_nna_0.0003 (a maximum 0.0036 bohr from its saddles) gave 0.004826
     * for a basin of 0.010062 on the wedge with an estimate of 1.9e-4, and 0.009215 with an estimate of 5.8e-4 on the sphere. */
    const int becke_wedge = symmetry_enabled && is_cartoon_wfn && !has_micro_shell && report->n_nuclei_without_attractor == 0;
    if (use_becke_super) {
        aim_flow_prepare_superbasin_launch(
            wfn, source, cps, order, nucleus, beta, n_attractors, options.density_cutoff, basins_out);
        n_integrations_started = becke_wedge ? n_orbit_representatives : n_attractors;
        if (n_unique_computed_out) *n_unique_computed_out = n_integrations_started;
        fatal_status = aim_flow_integrate_superbasins_becke(
            ctx, wfn, source, &options, n_attractors, basins_out,
            cps, report->search.n_written, search_rho_floor,
            becke_wedge ? &sym_grp : NULL,
            sample_sink, sample_user, use_becke_scale);
    }
    aim_flow_sink_buf sbuf = {0};
    const int retry_streams = options.max_angular_patches > 0 && options.max_angular_patches < 2048;
    if (!use_becke_super && (allow_becke_fallback || symmetry_enabled || retry_streams) && sample_sink != NULL) {
        int32_t nth_buf = ctx ? aim_ctx_num_threads(ctx) : 1;
        if (nth_buf < 1) nth_buf = 1;
        sbuf.n_threads = nth_buf;
        sbuf.buckets = (aim_flow_sink_buf_bucket *)calloc((size_t)nth_buf, sizeof(aim_flow_sink_buf_bucket));
        if (!sbuf.buckets) {
            free(representative); free(operation_index); free(fold_used);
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
        int32_t stab_buf[AIM_SYM_MAX_OPS];
        double sing_buf[3 * 64];
        aim_flow_site site = {symmetry_enabled ? &sym_grp : NULL, stab_buf, 0, sing_buf, 0, cps, report->search.n_written};
        if (symmetry_enabled) site.n_stab = aim_flow_attractor_stabilizer(&sym_grp, cp->xyz, nucleus[a], stab_buf);
        site.n_sing = aim_flow_singular_directions(cps, order, n_attractors, a, sing_buf, 64);
        const int32_t rc = aim_flow_integrate_one(ctx, wfn, source, cp->xyz, result->moment_origin_xyz,
                                                   result->beta_radius, &direction[3 * (size_t)a],
                                                   options.density_cutoff, options.flow_step_tolerance,
                                                   options.population_tolerance, options.max_angular_patches,
                                                   options.max_radial_panels, &site,
                                                   a, n_attractors, stream_sink, stream_sink_user,
                                                   fold_enabled && symmetry_enabled, &fold_used[a], result,
                                                   scalar_bie, scalar_bie_enabled ? &scalar_bie->basins[a] : NULL);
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
            aim_flow_project_result(wfn, source, cps, order, nucleus,
                                    &sym_grp.ops[operation_index[a]], a,
                                    &basins_out[representative[a]], &basins_out[a]);
            if (scalar_bie_enabled) scalar_bie->basins[a] = scalar_bie->basins[representative[a]];
            if (sbuf.buckets && fatal_status == AIM_OK && !fold_enabled) {
                const int32_t urc = aim_flow_sink_buf_unfold_partner(
                    &sbuf, representative[a], a, nucleus[a],
                    sym_grp.com,
                    &sym_grp.ops[operation_index[a]]);
                if (urc != AIM_OK) fatal_status = urc;
            }
        }
    }
    /* A certified closure deficit can remain after every representative passes its local estimate. Retry all complete
     * representatives together: the global residual does not identify which basin needs more angular or flow accuracy. */
    if (!use_becke_super && fatal_status == AIM_OK) {
        static const int32_t retry_caps[2] = {1024, 2048};
        static const int32_t closure_caps[2] = {2048, 4096};
        static const double closure_factors[2] = {0.2, 0.04};
        int32_t retry_stage = 0;
        int32_t closure_stage = 0;
        int32_t closure_refinement_started = 0;
        for (;;) {
            if (fatal_status != AIM_OK) break;
            int32_t any_unconv_rep = 0;
            int32_t closure_inputs_complete = 1;
            int32_t explicit_cap_room = 0;
            double retry_sum_N = 0.0;
            for (int32_t a = 0; a < n_attractors; ++a) {
                retry_sum_N += basins_out[a].N;
                if (representative[a] != a) continue;
                const int need_bie_retry = scalar_bie_enabled && !scalar_bie->basins[a].finite_converged;
                if ((!basins_out[a].converged || need_bie_retry) &&
                    basins_out[a].launch_samples_passed && basins_out[a].n_failed_streams == 0) {
                    any_unconv_rep = 1;
                }
                if (!basins_out[a].launch_samples_passed || basins_out[a].n_failed_streams != 0 ||
                    basins_out[a].n_angular_patches <= 0) {
                    closure_inputs_complete = 0;
                }
                if (basins_out[a].n_angular_patches > 0 &&
                    basins_out[a].n_angular_patches < max_angular_cap_used) {
                    explicit_cap_room = 1;
                }
            }
            const int closure_failed = aim_flow_closure_fails(
                source ? NULL : wfn, basins_out, n_attractors, &closure_options, retry_sum_N);
            int closure_refine = closure_failed && closure_inputs_complete && wfn != NULL && source == NULL &&
                                 !scalar_bie_enabled && (!sample_sink || sbuf.buckets != NULL);
            if (angular_cap_explicit && !explicit_cap_room && !(options.flow_step_tolerance > 1e-12)) {
                closure_refine = 0;
            }
            if (!angular_cap_explicit && options.max_angular_patches > 4096) closure_refine = 0;
            if (closure_stage >= 2) closure_refine = 0;
            if (closure_refinement_started && !closure_refine) break;
            /* Preserve the ordinary local-error retry sequence before introducing closure-driven refinement. */
            if (!closure_refinement_started && any_unconv_rep && normal_retry_available && retry_stage < 2) {
                closure_refine = 0;
            }

            aim_basin_flow_options retry_options = options;
            int32_t retry_patches = 0;
            int32_t retry_all_representatives = 0;
            if (closure_refine && closure_stage < 2) {
                const double factor = closure_factors[closure_stage];
                retry_options.population_tolerance = fmax(1e-10, options.population_tolerance * factor);
                retry_options.flow_step_tolerance = fmax(1e-12, options.flow_step_tolerance * factor);
                if (!(retry_options.population_tolerance < options.population_tolerance) &&
                    !(retry_options.flow_step_tolerance < options.flow_step_tolerance)) {
                    closure_refine = 0;
                } else {
                    retry_patches = angular_cap_explicit
                        ? max_angular_cap_used
                        : (max_angular_cap_used > closure_caps[closure_stage]
                               ? max_angular_cap_used : closure_caps[closure_stage]);
                    retry_all_representatives = 1;
                    ++closure_stage;
                    closure_refinement_started = 1;
                }
            }
            if (!closure_refine) {
                if (closure_refinement_started || !any_unconv_rep || !normal_retry_available || retry_stage >= 2) break;
                retry_patches = retry_caps[retry_stage++];
                if (retry_patches <= options.max_angular_patches) continue;
                if (retry_patches > max_angular_cap_used) max_angular_cap_used = retry_patches;
            }
            retry_options.max_angular_patches = retry_patches;

            for (int32_t a = 0; a < n_attractors; ++a) {
                const int need_bie_retry = scalar_bie_enabled && !scalar_bie->basins[a].finite_converged;
                if (representative[a] != a ||
                    (!retry_all_representatives && basins_out[a].converged && !need_bie_retry) ||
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
                int32_t stab_buf[AIM_SYM_MAX_OPS];
                double sing_buf[3 * 64];
                aim_flow_site site = {symmetry_enabled ? &sym_grp : NULL, stab_buf, 0, sing_buf, 0, cps, report->search.n_written};
                if (symmetry_enabled) site.n_stab = aim_flow_attractor_stabilizer(&sym_grp, cps[order[a]].xyz, nucleus[a], stab_buf);
                site.n_sing = aim_flow_singular_directions(cps, order, n_attractors, a, sing_buf, 64);
                const int32_t rc = aim_flow_integrate_one(
                    ctx, wfn, source, cps[order[a]].xyz, basins_out[a].moment_origin_xyz,
                    basins_out[a].beta_radius, &direction[3 * (size_t)a],
                    retry_options.density_cutoff, retry_options.flow_step_tolerance,
                    retry_options.population_tolerance, retry_options.max_angular_patches,
                    retry_options.max_radial_panels, &site,
                    a, n_attractors, stream_sink, stream_sink_user, fold_enabled && symmetry_enabled,
                    &fold_used[a], &basins_out[a], scalar_bie,
                    scalar_bie_enabled ? &scalar_bie->basins[a] : NULL);
                if (rc != AIM_OK) {
                    basins_out[a].status = rc;
                    basins_out[a].converged = 0;
                    if (rc != AIM_ERR_CONVERGE && fatal_status == AIM_OK) fatal_status = rc;
                }
                if (symmetry_enabled) {
                    for (int32_t p = 0; p < n_attractors; ++p) {
                        if (representative[p] == a && p != a) {
                            aim_flow_project_result(wfn, source, cps, order, nucleus,
                                                    &sym_grp.ops[operation_index[p]], p,
                                                    &basins_out[a], &basins_out[p]);
                            if (scalar_bie_enabled) scalar_bie->basins[p] = scalar_bie->basins[a];
                            if (sbuf.buckets && fatal_status == AIM_OK && !fold_enabled) {
                                const int32_t urc = aim_flow_sink_buf_unfold_partner(
                                    &sbuf, a, p, nucleus[p],
                                    sym_grp.com,
                                    &sym_grp.ops[operation_index[p]]);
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
            int any_unconv_post = 0;
            for (int32_t a = 0; a < n_attractors; ++a) {
                if (!basins_out[a].converged) {
                    any_unconv_post = 1;
                }
                if (!basins_out[a].launch_samples_passed || basins_out[a].n_failed_streams != 0) {
                    need_fallback = 1;
                    break;
                }
            }
            /* Try the independent partition whenever a regional estimate remains unresolved. */
            if (!need_fallback && any_unconv_post) need_fallback = 1;
        }
        if (need_fallback) {
            aim_flow_sink_buf_free(&sbuf);
            memset(basins_out, 0, (size_t)n_attractors * sizeof(*basins_out));
            aim_flow_prepare_superbasin_launch(
                wfn, source, cps, order, nucleus, beta, n_attractors, options.density_cutoff, basins_out);
            use_becke_super = 1;
            n_integrations_started = becke_wedge ? n_orbit_representatives : n_attractors;
            if (n_unique_computed_out) *n_unique_computed_out = n_integrations_started;
            fatal_status = aim_flow_integrate_superbasins_becke(
                ctx, wfn, source, &options, n_attractors, basins_out,
                cps, report->search.n_written, search_rho_floor,
                becke_wedge ? &sym_grp : NULL,
                sample_sink, sample_user, use_becke_scale);
        } else if (sbuf.buckets != NULL) {
            if (fatal_status == AIM_OK) {
                const int32_t frc = aim_flow_sink_buf_flush(&sbuf, sample_sink, sample_user);
                if (frc != AIM_OK) fatal_status = frc;
            }
            aim_flow_sink_buf_free(&sbuf);
        }
    }
    /* The sink's contract, written once everything that can change a basin's samples has run: the retries of the
     * unresolved basins and the Becke partition. A basin the partition integrated carries full images; a basin the
     * zero-flux flow integrated on a sector carries the weight of its images; a basin that is the image of another
     * carries no samples when the sink folds, and its representative's values otherwise. */
    if (contract && contract->capacity >= n_attractors && contract->representative && contract->operation_index &&
        contract->fold) {
        for (int32_t a = 0; a < n_attractors; ++a) {
            const int mapped = symmetry_enabled && representative[a] != a;
            contract->representative[a] = symmetry_enabled ? representative[a] : a;
            contract->operation_index[a] = symmetry_enabled ? operation_index[a] : 0;
            int32_t fold_a = 1;
            if (fold_enabled && symmetry_enabled && !use_becke_super && !mapped) {
                fold_a = fold_used[a];
            }
            contract->fold[a] = fold_a;
        }
        contract->n_basins = n_attractors;
        contract->n_computed = (symmetry_enabled && !(use_becke_super && !becke_wedge)) ? n_orbit_representatives : n_attractors;
        contract->map_valid = 1;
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
    if (fatal_status == AIM_OK && search_status == AIM_OK &&
        aim_flow_closure_fails(source ? NULL : wfn, basins_out, n_attractors, &closure_options, sum_N)) {
        for (int32_t a = 0; a < n_attractors; ++a) {
            basins_out[a].converged = 0;
            basins_out[a].status = AIM_ERR_CONVERGE;
        }
        report->n_unconverged_basins = n_attractors;
        any_unconverged = 1;
    }
    if (any_unconverged) report->status_flags |= AIM_DBAS_UNCONVERGED_BASIN;
    aim_sym_group_free(&sym_grp);
    free(representative); free(operation_index); free(fold_used);
    free(cps); free(order); free(nucleus); free(beta); free(direction);
    if (fatal_status != AIM_OK) return fatal_status;
    if (scalar_bie_enabled) {
        for (int32_t a = 0; a < n_attractors; ++a) {
            if (!scalar_bie->basins[a].converged) return AIM_ERR_CONVERGE;
        }
    }
    return (report->status_flags != 0 || any_unconverged || search_status != AIM_OK) ? AIM_ERR_CONVERGE : AIM_OK;
}

AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_integrate_wfn_basins_flow_scalar_bie(
    aim_ctx *ctx, const aim_wfn *wfn,
    const aim_cp_search_options *cp_options,
    const aim_basin_flow_options *flow_options,
    int32_t max_basins,
    aim_basin_flow_result *basins_out,
    aim_density_basins_report *report,
    aim_flow_scalar_bie_control *scalar_bie)
{
    if (!wfn || !scalar_bie) return AIM_ERR_ARG;
    return aim_integrate_density_basins_flow_mode(
        ctx, wfn, NULL, cp_options, flow_options, AIM_SYM_MAXIMAL,
        max_basins, basins_out, report, NULL, NULL, NULL, 1.0, NULL, scalar_bie, NULL);
}

int32_t aim_integrate_density_basins_flow(aim_ctx *ctx, const aim_wfn *wfn,
                                            const aim_cp_search_options *cp_options,
                                            const aim_basin_flow_options *flow_options,
                                            int32_t max_basins, aim_basin_flow_result *basins_out,
                                            aim_density_basins_report *report)
{
    return aim_integrate_density_basins_flow_mode(ctx, wfn, NULL, cp_options, flow_options, AIM_SYM_MAXIMAL,
                                                    max_basins, basins_out, report, NULL, NULL, NULL, 1.0, NULL, NULL, NULL);
}

#ifdef AIM_HAVE_HDF5
AIM_INTERNAL int32_t aim_integrate_density_basins_flow_scaled(
    aim_ctx *ctx, const aim_wfn *wfn, const aim_cp_search_options *cp_options,
    const aim_basin_flow_options *flow_options, int32_t max_basins,
    aim_basin_flow_result *basins_out, aim_density_basins_report *report,
    double becke_scale_factor)
{
    if (!wfn) return AIM_ERR_ARG;
    return aim_integrate_density_basins_flow_mode(ctx, wfn, NULL, cp_options, flow_options, AIM_SYM_MAXIMAL,
        max_basins, basins_out, report, NULL, NULL, NULL, becke_scale_factor, NULL, NULL, NULL);
}
#endif

int32_t aim_integrate_density_basins_flow_source(aim_ctx *ctx, const aim_density_source *source,
                                                   const aim_cp_search_options *cp_options,
                                                   const aim_basin_flow_options *flow_options,
                                                   int32_t max_basins, aim_basin_flow_result *basins_out,
                                                   aim_density_basins_report *report)
{
    return aim_integrate_density_basins_flow_mode(ctx, NULL, source, cp_options, flow_options, AIM_SYM_MAXIMAL,
                                                    max_basins, basins_out, report, NULL, NULL, NULL, 1.0, NULL, NULL, NULL);
}

int32_t aim_integrate_density_basins_flow_bounded_source(
    aim_ctx *ctx, const aim_density_source *source, const double source_lo_bohr[3], const double source_hi_bohr[3],
    double certified_omitted_population_abs_bound, const aim_cp_search_options *cp_options,
    const aim_basin_flow_options *flow_options, int32_t max_basins, aim_basin_flow_result *basins_out,
    aim_bounded_density_basins_report *report)
{
    if (!report) return AIM_ERR_ARG;
    memset(report, 0, sizeof(*report));
    report->flow.n_electrons = NAN;
    report->flow.closure_residual = NAN;
    report->flow.sum_L = NAN;
    report->flow.max_abs_L = NAN;
    report->certified_omitted_population_abs_bound = certified_omitted_population_abs_bound;
    if (!source_lo_bohr || !source_hi_bohr || !isfinite(certified_omitted_population_abs_bound) ||
        certified_omitted_population_abs_bound < 0.0 || max_basins < 1 || !basins_out ||
        aim_cps_check_source(source) != AIM_OK) return AIM_ERR_ARG;
    for (int32_t d = 0; d < 3; ++d) {
        if (!isfinite(source_lo_bohr[d]) || !isfinite(source_hi_bohr[d]) ||
            !(source_lo_bohr[d] < source_hi_bohr[d]))
            return AIM_ERR_ARG;
        report->source_cell_lo_bohr[d] = source_lo_bohr[d];
        report->source_cell_hi_bohr[d] = source_hi_bohr[d];
    }
    for (int32_t a = 0; a < source->n_centers; ++a) {
        if (!aim_flow_point_in_cell(&source->center_xyz[3u * (size_t)a], source_lo_bohr, source_hi_bohr)) {
            report->source_cell_respected = 0;
            return AIM_ERR_RANGE;
        }
    }
    report->source_cell_respected = 1;
    const double search_margin = (cp_options && cp_options->box_margin > 0.0) ? cp_options->box_margin
        : aim_ctx_param_f64_or(ctx, "cp.box_margin", 12.0);
    if (!isfinite(search_margin) || search_margin < 0.0) return AIM_ERR_ARG;
    double search_lo[3], search_hi[3];
    report->critical_point_search_box_fits_cell = 1;
    for (int32_t d = 0; d < 3; ++d) {
        double center_lo = source->center_xyz[d];
        double center_hi = center_lo;
        for (int32_t a = 1; a < source->n_centers; ++a) {
            const double value = source->center_xyz[3u * (size_t)a + (size_t)d];
            center_lo = fmin(center_lo, value);
            center_hi = fmax(center_hi, value);
        }
        search_lo[d] = center_lo - search_margin;
        search_hi[d] = center_hi + search_margin;
        if (!isfinite(search_lo[d]) || !isfinite(search_hi[d]) || search_lo[d] > search_hi[d]) return AIM_ERR_RANGE;
        if (search_lo[d] < source_lo_bohr[d] || search_hi[d] > source_hi_bohr[d]) {
            report->critical_point_search_box_fits_cell = 0;
            return AIM_ERR_RANGE;
        }
    }
    for (int32_t i = 0; i < source->n_extra_seeds; ++i) {
        const double *seed = &source->extra_seed_xyz[3u * (size_t)i];
        if (!aim_flow_point_in_cell(seed, source_lo_bohr, source_hi_bohr)) {
            report->source_cell_respected = 0;
            return AIM_ERR_RANGE;
        }
        if (!aim_flow_point_in_cell(seed, search_lo, search_hi)) {
            return AIM_ERR_RANGE;
        }
    }
    if (ctx && ctx->has_guide && ctx->guide.eval) return AIM_ERR_UNSUPPORTED;

    double requested_tolerance = 5e-5;
    if (flow_options && flow_options->population_tolerance > 0.0) {
        requested_tolerance = flow_options->population_tolerance;
    }
    const double population_tolerance = aim_basin_effective_population_tolerance(ctx, requested_tolerance);
    if (!isfinite(population_tolerance) || !(population_tolerance > 0.0)) return AIM_ERR_ARG;
    if (certified_omitted_population_abs_bound > population_tolerance) return AIM_ERR_CONVERGE;

    aim_flow_bounded_source bounded;
    memset(&bounded, 0, sizeof(bounded));
    bounded.base = source;
    memcpy(bounded.lo, source_lo_bohr, sizeof(bounded.lo));
    memcpy(bounded.hi, source_hi_bohr, sizeof(bounded.hi));
#if !defined(_MSC_VER) || defined(__clang__)
    atomic_init(&bounded.outside_cell, 0);
    atomic_init(&bounded.line_lost, 0);
#endif
    aim_density_source guarded = *source;
    guarded.eval = aim_flow_bounded_source_eval;
    guarded.user = &bounded;

    aim_flow_bounded_kinetic bounded_kinetic = {&bounded, ctx ? ctx->kinetic_eval : NULL, ctx ? ctx->kinetic_user : NULL};
    if (bounded_kinetic.eval) {
        ctx->kinetic_eval = aim_flow_bounded_kinetic_eval;
        ctx->kinetic_user = &bounded_kinetic;
    }
    int32_t rc = aim_integrate_density_basins_flow_mode(ctx, NULL, &guarded, cp_options, flow_options,
        AIM_SYM_MAXIMAL, max_basins, basins_out, &report->flow, NULL, NULL, NULL, 1.0, NULL, NULL, &bounded);
    if (bounded_kinetic.eval) {
        ctx->kinetic_eval = bounded_kinetic.eval;
        ctx->kinetic_user = bounded_kinetic.user;
    }
    /* A point outside the cell is refused before the source is asked. A trial step that was refused and then shortened has cost
     * nothing; a line or a node that was lost to the cell leaves its basin unconverged, and the result is refused. */
    int refused_points_lost = aim_flow_bounded_line_lost(&bounded) || rc != AIM_OK || report->flow.n_basins < 1 || report->flow.n_basins > max_basins;
    for (int32_t a = 0; !refused_points_lost && a < report->flow.n_basins; ++a) {
        if (!basins_out[a].converged || basins_out[a].n_failed_streams != 0) refused_points_lost = 1;
    }
    if (aim_flow_bounded_left_cell(&bounded) && refused_points_lost) {
        report->source_cell_respected = 0;
        report->population_error_budget_satisfied = 0;
        if (report->flow.n_basins > 0 && report->flow.n_basins <= max_basins) {
            report->flow.n_unconverged_basins = report->flow.n_basins;
            report->flow.status_flags |= AIM_DBAS_UNCONVERGED_BASIN;
            for (int32_t a = 0; a < report->flow.n_basins; ++a) {
                basins_out[a].converged = 0;
                basins_out[a].status = AIM_ERR_RANGE;
            }
        }
        return AIM_ERR_RANGE;
    }

    if (report->flow.n_basins < 1 || report->flow.n_basins > max_basins) {
        report->population_error_budget_satisfied = 0;
        return rc;
    }
    int32_t unconverged = 0;
    for (int32_t a = 0; a < report->flow.n_basins; ++a) {
        const double embedded_population_error = basins_out[a].estimated_error[0];
        if (!isfinite(embedded_population_error) ||
            embedded_population_error + certified_omitted_population_abs_bound > population_tolerance) {
            basins_out[a].converged = 0;
            basins_out[a].status = AIM_ERR_CONVERGE;
        }
        if (!basins_out[a].converged) ++unconverged;
    }
    report->flow.n_unconverged_basins = unconverged;
    report->population_error_budget_satisfied = unconverged == 0;
    if (unconverged > 0) {
        report->flow.status_flags |= AIM_DBAS_UNCONVERGED_BASIN;
        if (rc == AIM_OK) rc = AIM_ERR_CONVERGE;
    }
    return rc;
}

#ifdef AIM_HAVE_HDF5
AIM_INTERNAL int32_t aim_integrate_density_basins_flow_source_scaled(
    aim_ctx *ctx, const aim_density_source *source, const aim_cp_search_options *cp_options,
    const aim_basin_flow_options *flow_options, int32_t max_basins,
    aim_basin_flow_result *basins_out, aim_density_basins_report *report,
    double becke_scale_factor)
{
    if (!source) return AIM_ERR_ARG;
    return aim_integrate_density_basins_flow_mode(ctx, NULL, source, cp_options, flow_options, AIM_SYM_MAXIMAL,
        max_basins, basins_out, report, NULL, NULL, NULL, becke_scale_factor, NULL, NULL, NULL);
}
#endif

int32_t aim_integrate_density_basins_flow_sym(aim_ctx *ctx, const aim_wfn *wfn,
                                                const aim_cp_search_options *cp_options,
                                                const aim_basin_flow_options *flow_options,
                                                int32_t sym_mode, int32_t max_basins,
                                                aim_basin_flow_result *basins_out,
                                                aim_density_basins_report *report,
                                                int32_t *n_unique_computed_out)
{
    return aim_integrate_density_basins_flow_mode(ctx, wfn, NULL, cp_options, flow_options, sym_mode, max_basins,
                                                    basins_out, report, n_unique_computed_out, NULL, NULL, 1.0, NULL, NULL, NULL);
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
    return aim_integrate_density_basins_flow_mode(ctx, NULL, source, cp_options, flow_options, AIM_SYM_MAXIMAL,
                                                    max_basins, basins_out, report, NULL, sample_sink, sample_user, 1.0, NULL, NULL, NULL);
}

AIM_INTERNAL int32_t aim_integrate_density_basins_flow_sampled_sym(
    aim_ctx *ctx,
    const aim_density_source *source,
    const aim_cp_search_options *cp_options,
    const aim_basin_flow_options *flow_options,
    int32_t sym_mode,
    int32_t max_basins,
    aim_basin_flow_result *basins_out,
    aim_density_basins_report *report,
    aim_flow_sample_sink_fn sample_sink,
    void *sample_user)
{
    if (!source || !sample_sink) return AIM_ERR_ARG;
    return aim_integrate_density_basins_flow_mode(ctx, NULL, source, cp_options, flow_options, sym_mode,
                                                    max_basins, basins_out, report, NULL, sample_sink, sample_user, 1.0, NULL, NULL, NULL);
}

#ifdef AIM_HAVE_HDF5
AIM_INTERNAL int32_t aim_integrate_wfn_basins_flow_sampled_contract(
    aim_ctx *ctx, const aim_wfn *wfn, const aim_cp_search_options *cp_options,
    const aim_basin_flow_options *flow_options, int32_t max_basins,
    aim_basin_flow_result *basins_out, aim_density_basins_report *report,
    aim_flow_sample_sink_fn sample_sink, void *sample_user, double becke_scale_factor,
    aim_flow_sink_contract *contract)
{
    if (!wfn || !sample_sink) return AIM_ERR_ARG;
    return aim_integrate_density_basins_flow_mode(ctx, wfn, NULL, cp_options, flow_options, AIM_SYM_MAXIMAL,
        max_basins, basins_out, report, NULL, sample_sink, sample_user, becke_scale_factor, contract, NULL, NULL);
}
#endif

/* In confocal coordinates the IAS is the graph theta = b(u,phi). Its
 * gradient tangency equation is b_u = theta' - phi' b_phi, where primes
 * are the characteristic velocities per du. This includes azimuthal flow. */
typedef struct aim_prolate_domain {
    const aim_wfn *wfn;
    double *scratch;
    double center[3], axis[3], x[3], y[3], a, umax, initial_theta, tilt[2];
} aim_prolate_domain;

static void aim_prolate_point(const aim_prolate_domain *d, double cu, double su, double ct, double st,
                              double cp, double sp, double xyz[3])
{
    for (int j = 0; j < 3; ++j) {
        xyz[j] = d->center[j] + d->a * (cu * ct * d->axis[j] + su * st * (cp * d->x[j] + sp * d->y[j]));
    }
}

static int aim_prolate_slope(const aim_prolate_domain *d, double u, double theta, double phi, double *dtheta,
                             double *dphi)
{
    double cu = cosh(u), su = sinh(u), ct = cos(theta), st = sin(theta), cp = cos(phi), sp = sin(phi);
    double xyz[3], g[3], rho, gr = 0, gz = 0, gp = 0;
    aim_prolate_point(d, cu, su, ct, st, cp, sp, xyz);
    aim_eval_density_point_buf(d->wfn, xyz, 1, d->scratch, &rho, g, NULL, NULL, NULL, NULL);
    if (!isfinite(rho) || !aim_all_finite(g, 3)) {
        return 0;
    }
    if (rho < 1e-60) {
        return 2; /* bound the entire remaining shell below */
    }
    for (int j = 0; j < 3; ++j) {
        gr += g[j] * (cp * d->x[j] + sp * d->y[j]);
        gp += g[j] * (-sp * d->x[j] + cp * d->y[j]);
        gz += g[j] * d->axis[j];
    }
    double du = cu * st * gr + su * ct * gz;
    if (!(du < 0 && st > 0)) {
        return 0;
    }
    *dtheta = (su * ct * gr - cu * st * gz) / du;
    *dphi = (su * su + st * st) * gp / (su * st * du);
    return isfinite(*dtheta) && isfinite(*dphi);
}

typedef struct aim_prolate_ode_ctx {
    const aim_prolate_domain *d;
    int32_t nphi;
    const double *phi;
    const double *deriv;
    int32_t hit_tail;
} aim_prolate_ode_ctx;

static int32_t aim_prolate_rhs_cb(void *user, const double *y, double *dy_out, double *aux_out)
{
    aim_prolate_ode_ctx *ctx = (aim_prolate_ode_ctx *)user;
    const int32_t nphi = ctx->nphi;
    const double u = y[nphi];
    (void)aux_out;
    for (int32_t p = 0; p < nphi; ++p) {
        if (!(y[p] > 0.0 && y[p] < AIM_PI) || !isfinite(y[p])) return AIM_ERR_CONVERGE;
        double kt = 0.0, kp = 0.0;
        const int st = aim_prolate_slope(ctx->d, u, y[p], ctx->phi[p], &kt, &kp);
        if (st == 2) {
            ctx->hit_tail = 1;
            return AIM_ERR_CONVERGE;
        }
        if (st != 1) return AIM_ERR_CONVERGE;
        double angular_deriv = 0.0;
        for (int32_t q = 0; q < nphi; ++q) {
            angular_deriv += ctx->deriv[(p - q + nphi) % nphi] * (y[q] - y[p]);
        }
        dy_out[p] = kt - kp * angular_deriv;
        if (!isfinite(dy_out[p])) return AIM_ERR_CONVERGE;
    }
    dy_out[nphi] = 1.0;
    return AIM_OK;
}

static int32_t aim_prolate_jac_cb(
    void *user, const double *y, const double *dy, double *jac_rowmajor, double *norm_out)
{
    aim_prolate_ode_ctx *ctx = (aim_prolate_ode_ctx *)user;
    const aim_prolate_domain *d = ctx->d;
    const int32_t nphi = ctx->nphi;
    const int32_t dim = nphi + 1;
    const double u = y[nphi];
    const double cu = cosh(u), su = sinh(u);
    (void)dy;
    if (!(su > 0.0) || !isfinite(cu) || !isfinite(su)) return AIM_ERR_CONVERGE;
    memset(jac_rowmajor, 0, (size_t)dim * (size_t)dim * sizeof(double));
    double norm_inf = 0.0;

    for (int32_t p = 0; p < nphi; ++p) {
        const double th = y[p];
        if (!(th > 0.0 && th < AIM_PI) || !isfinite(th)) return AIM_ERR_CONVERGE;
        const double ct = cos(th), st = sin(th);
        const double cp = cos(ctx->phi[p]), sp = sin(ctx->phi[p]);
        if (!(st > 0.0)) return AIM_ERR_CONVERGE;
        double e_rho[3], e_phi[3], xyz[3], g[3], hess[9], rho = NAN;
        for (int j = 0; j < 3; ++j) {
            e_rho[j] = cp * d->x[j] + sp * d->y[j];
            e_phi[j] = -sp * d->x[j] + cp * d->y[j];
        }
        aim_prolate_point(d, cu, su, ct, st, cp, sp, xyz);
        aim_eval_density_point_buf(d->wfn, xyz, 2, d->scratch, &rho, g, hess, NULL, NULL, NULL);
        if (!isfinite(rho) || !aim_all_finite(g, 3) || !aim_all_finite(hess, 9)) return AIM_ERR_CONVERGE;
        if (rho < 1e-60) {
            ctx->hit_tail = 1;
            return AIM_ERR_CONVERGE;
        }
        double gr = 0.0, gp = 0.0, gz = 0.0;
        for (int j = 0; j < 3; ++j) {
            gr += g[j] * e_rho[j];
            gp += g[j] * e_phi[j];
            gz += g[j] * d->axis[j];
        }
        const double du = cu * st * gr + su * ct * gz;
        if (!(du < 0.0)) return AIM_ERR_CONVERGE;
        const double num_t = su * ct * gr - cu * st * gz;
        const double kt = num_t / du;
        const double s2 = su * su + st * st;
        const double den_p = su * st * du;
        const double kp = s2 * gp / den_p;

        double x_th[3], x_u[3], Hth[3], Hu[3];
        for (int j = 0; j < 3; ++j) {
            x_th[j] = d->a * (-cu * st * d->axis[j] + su * ct * e_rho[j]);
            x_u[j] = d->a * (su * ct * d->axis[j] + cu * st * e_rho[j]);
        }
        for (int r = 0; r < 3; ++r) {
            Hth[r] = hess[3 * r + 0] * x_th[0] + hess[3 * r + 1] * x_th[1] + hess[3 * r + 2] * x_th[2];
            Hu[r] = hess[3 * r + 0] * x_u[0] + hess[3 * r + 1] * x_u[1] + hess[3 * r + 2] * x_u[2];
        }
        double gr_th = 0.0, gp_th = 0.0, gz_th = 0.0, gr_u = 0.0, gp_u = 0.0, gz_u = 0.0;
        for (int j = 0; j < 3; ++j) {
            gr_th += Hth[j] * e_rho[j]; gp_th += Hth[j] * e_phi[j]; gz_th += Hth[j] * d->axis[j];
            gr_u += Hu[j] * e_rho[j];   gp_u += Hu[j] * e_phi[j];   gz_u += Hu[j] * d->axis[j];
        }
        const double du_th = cu * ct * gr - su * st * gz + cu * st * gr_th + su * ct * gz_th;
        const double nt_th = -su * st * gr - cu * ct * gz + su * ct * gr_th - cu * st * gz_th;
        const double kt_th = (nt_th - kt * du_th) / du;
        const double dp_th = su * ct * du + su * st * du_th;
        const double kp_th = ((2.0 * st * ct * gp + s2 * gp_th) - kp * dp_th) / den_p;

        const double du_u = su * st * gr + cu * ct * gz + cu * st * gr_u + su * ct * gz_u;
        const double nt_u = cu * ct * gr - su * st * gz + su * ct * gr_u - cu * st * gz_u;
        const double kt_u = (nt_u - kt * du_u) / du;
        const double dp_u = cu * st * du + su * ct * du_u;
        const double kp_u = ((2.0 * su * cu * gp + s2 * gp_u) - kp * dp_u) / den_p;

        double angular_deriv = 0.0, d_sum = 0.0;
        for (int32_t q = 0; q < nphi; ++q) {
            if (q == p) continue;
            const double dq = ctx->deriv[(p - q + nphi) % nphi];
            angular_deriv += dq * (y[q] - th);
            d_sum += dq;
            jac_rowmajor[(size_t)p * (size_t)dim + (size_t)q] = -kp * dq;
        }
        jac_rowmajor[(size_t)p * (size_t)dim + (size_t)p] =
            kt_th - kp_th * angular_deriv + kp * d_sum;
        jac_rowmajor[(size_t)p * (size_t)dim + (size_t)nphi] = kt_u - kp_u * angular_deriv;

        double row_sum = 0.0;
        for (int32_t c = 0; c < dim; ++c) row_sum += fabs(jac_rowmajor[(size_t)p * (size_t)dim + (size_t)c]);
        if (!isfinite(row_sum)) return AIM_ERR_CONVERGE;
        norm_inf = fmax(norm_inf, row_sum);
    }
    if (norm_out) *norm_out = norm_inf;
    return isfinite(norm_inf) ? AIM_OK : AIM_ERR_CONVERGE;
}

typedef struct aim_prolate_u_state {
    double  y[AIM_ODE_MAX_DIM];
    double  dy[AIM_ODE_MAX_DIM];
    double  h_cur;
    int32_t explicit_rejections;
    int32_t rodas_steps_left;
    int     tail;
    int     hit_tail;
} aim_prolate_u_state;

typedef struct aim_prolate_t_ctx {
    const aim_prolate_domain *d;
    int32_t b;
    int     want_abs;
    double  su;
    double  cu;
    double  cp;
    double  sp;
} aim_prolate_t_ctx;

typedef struct aim_prolate_u_ctx {
    const aim_prolate_domain *d;
    int32_t               n_az;
    double                phi[64];
    double                deriv[64];
    double                tol;
    aim_quad_1d_opts      t_opts;
    aim_prolate_u_state   state;
} aim_prolate_u_ctx;

static int32_t aim_prolate_u_save(void *buf, void *user)
{
    const aim_prolate_u_ctx *u = (const aim_prolate_u_ctx *)user;
    memcpy(buf, &u->state, sizeof(u->state));
    return AIM_OK;
}

static int32_t aim_prolate_u_restore(const void *buf, void *user)
{
    aim_prolate_u_ctx *u = (aim_prolate_u_ctx *)user;
    memcpy(&u->state, buf, sizeof(u->state));
    return AIM_OK;
}

static int32_t aim_prolate_t_fn(double t, double *f_out, void *user)
{
    const aim_prolate_t_ctx *c = (const aim_prolate_t_ctx *)user;
    const aim_prolate_domain *d = c->d;
    double st = sin(t), ct = cos(t);
    double xyz[3], rho = 0.0, G = 0.0, K = 0.0;
    aim_prolate_point(d, c->cu, c->su, ct, st, c->cp, c->sp, xyz);
    aim_eval_density_point_buf(d->wfn, xyz, 2, d->scratch, &rho, NULL, NULL, NULL, &G, &K);
    if (!isfinite(rho) || !isfinite(G) || !isfinite(K)) return AIM_ERR_CONVERGE;
    const double jac = d->a * d->a * d->a * c->su * st * (c->su * c->su + st * st);
    double val[6] = {rho, 0.0, 0.0, 0.0, G, K};
    for (int j = 0; j < 3; ++j) {
        val[1 + j] = -(xyz[j] - d->wfn->atom_xyz[3 * c->b + j]) * rho;
    }
    for (int j = 0; j < 6; ++j) {
        double v = jac * val[j];
        f_out[j] = v;
        f_out[6 + j] = c->want_abs ? fabs(v) : 0.0;
    }
    return AIM_OK;
}

static int32_t aim_prolate_u_fn(double u, double *f_out, void *user)
{
    aim_prolate_u_ctx *c = (aim_prolate_u_ctx *)user;
    aim_prolate_u_state *s = &c->state;
    const aim_prolate_domain *d = c->d;
    const int32_t n_az = c->n_az;
    aim_prolate_ode_ctx octx = {d, n_az, c->phi, c->deriv, s->hit_tail};

    while (!s->tail && s->y[n_az] < u - 1e-13 * fmax(1.0, u)) {
        const double rem = u - s->y[n_az];
        double h_try = fmin(rem, fmax(1e-11, s->h_cur));
        const int clamp_end = (h_try >= rem * (1.0 - 1e-12));
        const double h_min = 1e-10 * fmin(1.0, fmax(s->y[n_az], 1e-6));
        double acc = 0.0;
        const int32_t rc = aim_oden_advance_step(
            n_az + 1, aim_prolate_rhs_cb, aim_prolate_jac_cb, &octx,
            c->tol, c->tol, h_min, fmin(0.05, rem), 3, 2.5, 3,
            s->y, s->dy, &h_try, &s->explicit_rejections, &s->rodas_steps_left,
            NULL, &acc, NULL);
        if (octx.hit_tail) {
            s->tail = 1;
            s->hit_tail = 1;
            break;
        }
        if (rc != AIM_OK) return rc;
        if (!clamp_end || h_try > s->h_cur) s->h_cur = h_try;
    }

    memset(f_out, 0, 24u * sizeof(double));
    const double su = sinh(u), cu = cosh(u);
    const double wp = AIM_TWO_PI / (double)n_az;
    for (int32_t p = 0; p < n_az; ++p) {
        aim_prolate_t_ctx tctx = {d, 0, s->tail, su, cu, cos(c->phi[p]), sin(c->phi[p])};
        for (int b = 0; b < 2; ++b) {
            tctx.b = b;
            double lo = (b == 0) ? s->y[p] : 0.0;
            double hi = (b == 0) ? AIM_PI : s->y[p];
            double tval[12] = {0};
            int32_t rc = aim_quad_1d_vec(NULL, lo, hi, 12, aim_prolate_t_fn, &tctx, &c->t_opts, tval, NULL);
            if (rc != AIM_OK) return rc;
            for (int j = 0; j < 6; ++j) {
                f_out[6 * b + j] += wp * tval[j];
                if (s->tail) f_out[12 + 6 * b + j] += wp * tval[6 + j];
            }
        }
    }
    return AIM_OK;
}

static int aim_prolate_level(const aim_prolate_domain *d, int level, double result[2][6],
                             double uncertain[2][6])
{
    const int n_az = 8 << level;
    if (n_az + 1 > AIM_ODE_MAX_DIM || n_az > 64) return 0;
    aim_prolate_u_ctx uctx;
    memset(&uctx, 0, sizeof(uctx));
    uctx.d = d;
    uctx.n_az = n_az;
    /* Fourier differentiation on equally spaced periodic angles. */
    for (int i = 1; i < n_az; ++i) {
        uctx.deriv[i] = (i % 2 ? -0.5 : 0.5) / tan(AIM_PI * i / n_az);
    }
    const double last = 1e-5 / (1 + level);
    for (int p = 0; p < n_az; ++p) {
        uctx.phi[p] = AIM_TWO_PI * (p + 0.5) / n_az;
        uctx.state.y[p] = d->initial_theta + last * (d->tilt[0] * cos(uctx.phi[p]) + d->tilt[1] * sin(uctx.phi[p]));
    }
    uctx.state.y[n_az] = last;
    aim_prolate_ode_ctx octx = {d, n_az, uctx.phi, uctx.deriv, 0};
    if (aim_prolate_rhs_cb(&octx, uctx.state.y, uctx.state.dy, NULL) != AIM_OK) {
        if (!octx.hit_tail) return 0;
    }
    uctx.tol = 1e-8 / (1 + level);
    uctx.state.h_cur = fmin(0.01 / (1 + level), 0.15 * last);
    uctx.state.tail = octx.hit_tail;
    uctx.state.hit_tail = octx.hit_tail;
    uctx.t_opts = (aim_quad_1d_opts){fmax(1e-11, 0.1 * uctx.tol), fmax(1e-10, uctx.tol), 64, 10, 0, 0, NULL};
    const aim_quad_1d_opts u_opts = {fmax(1e-11, 0.1 * uctx.tol), fmax(1e-10, uctx.tol), 256, 12, 0, 0, NULL};
    double u_int[24] = {0};
    int32_t rc = aim_quad_1d_mono(
        NULL, 0.0, d->umax, 24,
        sizeof(aim_prolate_u_state), aim_prolate_u_save, aim_prolate_u_restore,
        aim_prolate_u_fn, &uctx, &u_opts, u_int, NULL);
    if (rc != AIM_OK) return 0;
    for (int b = 0; b < 2; ++b) {
        for (int j = 0; j < 6; ++j) {
            result[b][j] = u_int[6 * b + j];
            uncertain[b][j] = u_int[12 + 6 * b + j];
        }
    }
    return 1;
}

int32_t aim_integrate_diatomic_basins(aim_ctx *ctx, const aim_wfn *wfn, const aim_cp_search_options *opts,
                                      double tolerance, aim_basin_flow_result out[2],
                                      aim_density_basins_report *report)
{
    if (!wfn || !out || !report || !isfinite(tolerance) || !(tolerance > 0)) {
        return AIM_ERR_ARG;
    }
    memset(report, 0, sizeof(*report));
    memset(out, 0, 2 * sizeof(*out));
    if (wfn->n_atoms != 2 || wfn->nao < 1 || wfn->n_no < 1 || wfn->n_edf || !wfn->terms ||
        !wfn->ao_term_off || !wfn->no_C || !wfn->no_occ) {
        return AIM_ERR_UNSUPPORTED;
    }
    if (wfn->nao > INT32_MAX / 10 || (size_t)wfn->nao > SIZE_MAX / (10 * sizeof(double))) {
        return AIM_ERR_RANGE;
    }
    aim_cp cps[64];
    int32_t rc = aim_search_critical_points(ctx, wfn, opts, 64, cps, &report->search);
    if (rc != AIM_OK) {
        if (report->search.status_flags & AIM_CPS_PH_MISMATCH) {
            report->status_flags |= AIM_DBAS_PH_MISMATCH;
        }
        return rc;
    }
    if (report->search.n_written < 3 || report->search.counts_nbrc[0] != 2 ||
        report->search.counts_nbrc[1] != 1) {
        return AIM_ERR_UNSUPPORTED;
    }
    aim_prolate_domain d = {0};
    d.wfn = wfn;
    d.a = 0.5 * aim_flow_distance(wfn->atom_xyz, wfn->atom_xyz + 3);
    if (!isfinite(d.a) || !(d.a > 0)) {
        return AIM_ERR_ARG;
    }
    for (int j = 0; j < 3; ++j) {
        d.center[j] = 0.5 * (wfn->atom_xyz[j] + wfn->atom_xyz[3 + j]);
        d.axis[j] = (wfn->atom_xyz[3 + j] - wfn->atom_xyz[j]) / (2 * d.a);
    }
    int first = fabs(d.axis[0]) < 0.80 ? 0 : 1;
    double length = sqrt(1 - d.axis[first] * d.axis[first]);
    for (int j = 0; j < 3; ++j) {
        d.x[j] = ((j == first ? 1.0 : 0.0) - d.axis[j] * d.axis[first]) / length;
    }
    for (int j = 0; j < 3; ++j) {
        d.y[j] = d.axis[(j + 1) % 3] * d.x[(j + 2) % 3] - d.axis[(j + 2) % 3] * d.x[(j + 1) % 3];
    }
    double min_alpha = DBL_MAX;
    for (int t = 0; t < wfn->ao_term_off[wfn->nao]; ++t) {
        const aim_prim_term *prim = &wfn->terms[t];
        if (aim_flow_distance(prim->center, wfn->atom_xyz) > 1e-12 &&
            aim_flow_distance(prim->center, wfn->atom_xyz + 3) > 1e-12) {
            return AIM_ERR_UNSUPPORTED;
        }
        if (!aim_alpha_ok(prim->alpha)) {
            return AIM_ERR_RANGE;
        }
        min_alpha = fmin(min_alpha, prim->alpha);
    }
    /* At the outer ellipsoid all centres lie at least sqrt(100/min_alpha)
     * away. Increase this distance on every refinement to check the tails. */
    d.umax = acosh(1 + sqrt(100 / min_alpha) / d.a);
    if (!isfinite(d.umax) || !(d.umax > 0)) {
        return AIM_ERR_RANGE;
    }
    int mask = 0, bond = -1;
    for (int i = 0; i < report->search.n_written; ++i) {
        if (cps[i].type == AIM_CP_BOND) {
            double z = 0, dr2 = 0;
            for (int j = 0; j < 3; ++j) {
                z += (cps[i].xyz[j] - d.center[j]) * d.axis[j];
            }
            for (int j = 0; j < 3; ++j) {
                double dx = cps[i].xyz[j] - d.center[j] - z * d.axis[j];
                dr2 += dx * dx;
            }
            if (fabs(z) >= d.a || sqrt(dr2) > 1e-8 * d.a) {
                return AIM_ERR_UNSUPPORTED;
            }
            d.initial_theta = acos(z / d.a);
            bond = i;
        } else if (cps[i].type == AIM_CP_ATTRACTOR) {
            int b = aim_flow_nucleus_for_attractor(wfn, cps[i].xyz);
            if (b < 0 || b > 1 || (mask & (1 << b))) {
                return AIM_ERR_UNSUPPORTED;
            }
            mask |= 1 << b;
            out[b].attractor_index = b;
            out[b].atom_index = b;
            out[b].nuclear_charge = wfn->atomic_Z[b];
            memcpy(out[b].attractor_xyz, cps[i].xyz, 3 * sizeof(double));
            memcpy(out[b].moment_origin_xyz, &wfn->atom_xyz[3 * b], 3 * sizeof(double));
        }
    }
    if (mask != 3 || bond < 0 || !(d.initial_theta > 0)) {
        return AIM_ERR_UNSUPPORTED;
    }
    d.scratch = calloc((size_t)wfn->nao * 10, sizeof(double));
    if (!d.scratch) {
        return AIM_ERR_NOMEM;
    }
    /* The two downhill directions at the saddle span the tangent plane of
     * the IAS. Start in this plane and check that its uphill bond path
     * connects the two attractors controlling this partition. */
    double hess[9], eigen[3], vec[9], rho;
    aim_eval_density_point_buf(wfn, cps[bond].xyz, 2, d.scratch, &rho, NULL, hess, NULL, NULL, NULL);
    rc = aim_dsyev(3, hess, eigen, vec);
    if (rc != AIM_OK) {
        free(d.scratch);
        return rc;
    }
    double nz = 0;
    for (int j = 0; j < 3; ++j) {
        nz += vec[3 * j + 2] * d.axis[j];
        d.tilt[0] += vec[3 * j + 2] * d.x[j];
        d.tilt[1] += vec[3 * j + 2] * d.y[j];
    }
    if (!(eigen[0] < 0 && eigen[1] < 0 && eigen[2] > 0) || !(fabs(nz) > sqrt(DBL_EPSILON))) {
        free(d.scratch);
        return AIM_ERR_UNSUPPORTED;
    }
    d.tilt[0] /= nz;
    d.tilt[1] /= nz;
    int32_t ends[2] = {-1, -1};
    double step = (ctx && aim_ctx_param_is_set_key(ctx, "cp.path_max_step"))
        ? aim_ctx_param_f64_or(ctx, "cp.path_max_step", 0.01 * d.a) : (0.01 * d.a);
    int32_t path_max_steps = (ctx && aim_ctx_param_is_set_key(ctx, "cp.path_max_steps"))
        ? (int32_t)aim_ctx_param_i64_or(ctx, "cp.path_max_steps", 1024) : 1024;
    if (path_max_steps < 16) path_max_steps = 16;
    double *path = (double *)malloc(3u * (size_t)path_max_steps * sizeof(double));
    if (!path) {
        free(d.scratch);
        return AIM_ERR_NOMEM;
    }
    for (int k = 0; k < 2; ++k) {
        rc = aim_trace_bond_path(wfn, cps[bond].xyz, 2 * k - 1, step, path_max_steps, path, &ends[k]);
        if (rc < 0) {
            free(path);
            free(d.scratch);
            return rc;
        }
    }
    free(path);
    if (!((ends[0] == 0 && ends[1] == 1) || (ends[0] == 1 && ends[1] == 0))) {
        free(d.scratch);
        return AIM_ERR_UNSUPPORTED;
    }
    double previous[2][6] = {{0}};
    rc = AIM_ERR_CONVERGE;
    for (int level = 0; level < 4; ++level) {
        d.umax = acosh(1 + sqrt((100 + 12.0 * level) / min_alpha) / d.a);
        double current[2][6] = {{0}}, tail[2][6] = {{0}};
        if (!aim_prolate_level(&d, level, current, tail)) {
            break;
        }
        int nfail = 0;
        for (int b = 0; b < 2; ++b) {
            aim_basin_flow_result *r = &out[b];
            r->N = current[b][0];
            r->q = r->nuclear_charge - r->N;
            memcpy(r->dipole, current[b] + 1, sizeof(r->dipole));
            r->G = current[b][4];
            r->K = current[b][5];
            r->L = r->K - r->G;
            r->n_streams = 8 << level;
            r->beta_radius = r->minimum_launch_outward = r->maximum_flow_parameter = NAN;
            /* The divergence theorem gives K-G = -1/4 integral grad(rho).n dS
             * on each basin, an independent check on the integrated surface. */
            r->converged = level > 0 && fabs(r->L) <= tolerance * fmax(1.0, fabs(r->G) + fabs(r->K));
            for (int j = 0; j < 6; ++j) {
                r->estimated_radial_error[j] = r->estimated_angular_error[j] = NAN;
                r->estimated_error[j] = fabs(current[b][j] - previous[b][j]) + tail[0][j] + tail[1][j];
                if (j >= 1 && j <= 3) {
                    r->estimated_error[j] += (tail[0][0] + tail[1][0]) * 2 * d.a;
                }
                if (!isfinite(current[b][j]) || !isfinite(r->estimated_error[j])) {
                    r->converged = 0;
                }
                double scale = j == 0 ? 1.0 : fmax(1.0, fabs(current[b][j]));
                if (r->estimated_error[j] > tolerance * scale) {
                    r->converged = 0;
                }
            }
            r->status = r->converged ? AIM_OK : AIM_ERR_CONVERGE;
            nfail += !r->converged;
        }
        report->n_attractors = report->n_basins = report->n_nuclear = 2;
        report->n_electrons = wfn->nelec;
        report->sum_N = out[0].N + out[1].N;
        report->sum_L = out[0].L + out[1].L;
        report->max_abs_L = fmax(fabs(out[0].L), fabs(out[1].L));
        report->closure_residual = report->sum_N - wfn->nelec;
        report->n_unconverged_basins = nfail;
        if (nfail == 0 && fabs(report->closure_residual) <= 2 * tolerance) {
            rc = AIM_OK;
            break;
        }
        memcpy(previous, current, sizeof(previous));
    }
    free(d.scratch);
    if (rc != AIM_OK) {
        report->status_flags |= AIM_DBAS_UNCONVERGED_BASIN;
        if (report->n_unconverged_basins == 0) {
            report->n_unconverged_basins = 2;
            for (int b = 0; b < 2; ++b) {
                out[b].status = rc;
                out[b].converged = 0;
            }
        }
    }
    return rc;
}
