/*
 * aim_wfx_4c_allspace.c — One-basin, all-space four-component Maxwell field reference
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_4c_internal.h"

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

typedef struct aim_4c_allspace_state {
    const aim_wfx_4c_density *density;
    aim_density_source source;
    aim_4c_bie_engine engine;
    aim_4c_pair_transition_basis basis;
    aim_4c_pair_transition_fields fields;
    aim_kinetic_eval_fn kinetic_eval;
    double *source_scratch;
    double *kinetic_scratch;
} aim_4c_allspace_state;

static void aim_4c_allspace_kahan_add(double x, double *sum, double *correction)
{
    const double y = x - *correction;
    const double t = *sum + y;
    *correction = (t - *sum) - y;
    *sum = t;
}

static int aim_4c_allspace_close_scaled(double got, double want, double abs_tol, double rel_tol)
{
    return isfinite(got) && isfinite(want) &&
           fabs(got - want) <= abs_tol + rel_tol * fmax(fabs(got), fabs(want));
}

static void aim_4c_allspace_state_free(aim_4c_allspace_state *state)
{
    if (!state) return;
    aim_4c_pair_transition_fields_free(&state->fields);
    aim_4c_pair_transition_basis_free(&state->basis);
    aim_4c_bie_engine_free(&state->engine);
    free(state->source_scratch);
    free(state->kinetic_scratch);
    memset(state, 0, sizeof(*state));
}

static int32_t aim_4c_allspace_state_init(
    aim_4c_allspace_state *state, const aim_wfx_4c_density *density)
{
    if (!state || !density) return AIM_ERR_ARG;
    memset(state, 0, sizeof(*state));
    if (density->n_atoms != 1 || density->real_n_atoms != 1 || !density->atomic_Z || !density->atom_xyz ||
        !density->center_role || density->center_role[0] != AIM_CENTER_NUCLEUS ||
        !isfinite(density->atomic_Z[0]) || density->atomic_Z[0] <= 0.0 ||
        !isfinite(density->atom_xyz[0]) || !isfinite(density->atom_xyz[1]) || !isfinite(density->atom_xyz[2]) ||
        (density->nuclear_zeta && (!isfinite(density->nuclear_zeta[0]) || density->nuclear_zeta[0] < 0.0)) ||
        density->has_active_2rdm || density->pair_unavailable || density->xc_tier == AIM_XC_UNAVAILABLE ||
        density->n_active_spinors <= 0) return AIM_ERR_UNSUPPORTED;

    state->density = density;
    int32_t rc = aim_wfx_4c_density_as_source(density, &state->source);
    if (rc != AIM_OK) return rc;
    if (state->source.n_scratch <= 0 ||
        (uint64_t)state->source.n_scratch > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    state->source_scratch = (double *)calloc((size_t)state->source.n_scratch, sizeof(double));
    if (!state->source_scratch) return AIM_ERR_NOMEM;

    aim_int kinetic_scratch = 0;
    rc = aim_wfx_4c_density_as_kinetic_source(density, &state->kinetic_eval, &kinetic_scratch);
    if (rc != AIM_OK) return rc;
    if (kinetic_scratch <= 0 || (uint64_t)kinetic_scratch > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    state->kinetic_scratch = (double *)calloc((size_t)kinetic_scratch, sizeof(double));
    if (!state->kinetic_scratch) return AIM_ERR_NOMEM;

    rc = aim_4c_bie_engine_build(density,
                                 AIM_4C_BIE_COULOMB | AIM_4C_BIE_GAUNT | AIM_4C_BIE_BREIT,
                                 &state->engine);
    if (rc != AIM_OK) return rc;
    rc = aim_4c_pair_transition_basis_build(density, &state->basis);
    if (rc != AIM_OK) return rc;
    return aim_4c_pair_transition_fields_init(density->n_active_spinors, &state->fields);
}

static int32_t aim_4c_allspace_onebody_expectation(
    const aim_4c_allspace_state *state, const aim_4c_pair_complex *matrix, double *value_out)
{
    if (!state || !state->density || !state->engine.d_dense_re || !state->engine.d_dense_im || !matrix || !value_out)
        return AIM_ERR_ARG;
    const size_t n = (size_t)state->density->n_active_spinors;
    if (n == 0u || n > SIZE_MAX / n) return AIM_ERR_RANGE;
    double real = 0.0, real_c = 0.0, imag = 0.0, imag_c = 0.0;
    for (size_t pq = 0; pq < n * n; ++pq) {
        const double dr = state->engine.d_dense_re[pq];
        const double di = state->engine.d_dense_im[pq];
        const double mr = matrix[pq].re;
        const double mi = matrix[pq].im;
        if (!isfinite(dr) || !isfinite(di) || !isfinite(mr) || !isfinite(mi)) return AIM_ERR_RANGE;
        aim_4c_allspace_kahan_add(dr * mr - di * mi, &real, &real_c);
        aim_4c_allspace_kahan_add(dr * mi + di * mr, &imag, &imag_c);
    }
    if (!isfinite(real) || !isfinite(imag)) return AIM_ERR_RANGE;
    if (fabs(imag) > 512.0 * DBL_EPSILON * fmax(1.0, fabs(real))) return AIM_ERR_PARSE;
    *value_out = real;
    return AIM_OK;
}

static int32_t aim_4c_allspace_point(
    aim_4c_allspace_state *state, const double xyz[3], double values[AIM_4C_ALLSPACE_N_VALUES])
{
    if (!state || !xyz || !values) return AIM_ERR_ARG;
    const aim_wfx_4c_density *density = state->density;
    double rho = NAN, kinetic = NAN, kinetic_unused = NAN;
    int32_t rc = state->source.eval(state->source.user, xyz, 0, state->source_scratch, &rho, NULL, NULL);
    if (rc != AIM_OK) return rc;
    rc = state->kinetic_eval((void *)density, xyz, state->kinetic_scratch, &kinetic, &kinetic_unused);
    if (rc != AIM_OK) return rc;
    rc = aim_4c_pair_transition_fields_at(density, &state->basis, xyz, &state->fields);
    if (rc != AIM_OK) return rc;
    aim_4c_pair_field_result pair;
    rc = aim_4c_pair_transition_field_contract(&state->engine, &state->fields, &pair);
    if (rc != AIM_OK) return rc;

    const size_t n = (size_t)density->n_active_spinors;
    if (n == 0u || n > SIZE_MAX / n) return AIM_ERR_RANGE;
    const size_t n2 = n * n;
    const aim_4c_pair_complex *charge = state->fields.values +
        (size_t)AIM_4C_PAIR_TRANSITION_CHARGE_SOURCE * n2;
    const aim_4c_pair_complex *electric[3];
    for (int32_t axis = 0; axis < 3; ++axis) {
        electric[axis] = state->fields.values +
            ((size_t)AIM_4C_PAIR_TRANSITION_ELECTRIC_X + (size_t)axis) * n2;
    }
    double electron_charge = NAN, electron_field[3] = {NAN, NAN, NAN};
    rc = aim_4c_allspace_onebody_expectation(state, charge, &electron_charge);
    if (rc != AIM_OK) return rc;
    for (int32_t axis = 0; axis < 3; ++axis) {
        rc = aim_4c_allspace_onebody_expectation(state, electric[axis], &electron_field[axis]);
        if (rc != AIM_OK) return rc;
    }
    if (!isfinite(rho) || !isfinite(kinetic) ||
        !aim_4c_allspace_close_scaled(-electron_charge, rho, 2e-12, 2e-11)) return AIM_ERR_PARSE;

    const double dx = xyz[0] - density->atom_xyz[0];
    const double dy = xyz[1] - density->atom_xyz[1];
    const double dz = xyz[2] - density->atom_xyz[2];
    const double r2 = dx * dx + dy * dy + dz * dz;
    const double r = sqrt(r2);
    if (!(r > 0.0) || !isfinite(r)) return AIM_ERR_RANGE;
    const double zeta = density->nuclear_zeta ? density->nuclear_zeta[0] : 0.0;
    const double charge_nuc = density->atomic_Z[0];
    const double nuclear_phi = zeta > 0.0 ? aim_nuclear_gaussian_potential(charge_nuc, zeta, r) : charge_nuc / r;
    const double field_factor = zeta > 0.0 ? aim_nuclear_gaussian_field_factor(charge_nuc, zeta, r) :
                                charge_nuc / (r2 * r);
    const double cross = dx * field_factor * electron_field[0] +
                         dy * field_factor * electron_field[1] +
                         dz * field_factor * electron_field[2];
    if (!isfinite(nuclear_phi) || !isfinite(cross)) return AIM_ERR_RANGE;

    values[AIM_4C_ALLSPACE_N] = rho;
    values[AIM_4C_ALLSPACE_T_DIRAC_SIGNED] = kinetic;
    values[AIM_4C_ALLSPACE_VNE_ENDPOINT] = -rho * nuclear_phi;
    values[AIM_4C_ALLSPACE_VNE_FIELD] = cross / (4.0 * AIM_PI);
    values[AIM_4C_ALLSPACE_C_ENDPOINT] = pair.coulomb.endpoint;
    values[AIM_4C_ALLSPACE_C_VOLUME] = pair.coulomb.volume;
    values[AIM_4C_ALLSPACE_G_ENDPOINT] = pair.gaunt.endpoint;
    values[AIM_4C_ALLSPACE_G_VOLUME] = pair.gaunt.volume;
    values[AIM_4C_ALLSPACE_R_ENDPOINT] = pair.retardation.endpoint;
    values[AIM_4C_ALLSPACE_R_VOLUME] = pair.retardation.volume;
    values[AIM_4C_ALLSPACE_B_ENDPOINT] = pair.breit.endpoint;
    values[AIM_4C_ALLSPACE_B_VOLUME] = pair.breit.volume;
    for (int32_t k = 0; k < AIM_4C_ALLSPACE_N_VALUES; ++k) {
        if (!isfinite(values[k])) return AIM_ERR_RANGE;
    }
    return AIM_OK;
}

static int32_t aim_4c_allspace_panel(
    aim_4c_allspace_state *state, int32_t order, double lo, double hi, int32_t compactified,
    const double *directions, const double *angular_weights, int32_t n_ang,
    double integral[AIM_4C_ALLSPACE_N_VALUES], int64_t *n_points_out)
{
    double *nodes = NULL, *weights = NULL;
    int32_t rc = aim_quad_sample_gauss_n(order, &nodes, &weights);
    if (rc != AIM_OK) return rc;
    double sums[AIM_4C_ALLSPACE_N_VALUES] = {0.0};
    double corrections[AIM_4C_ALLSPACE_N_VALUES] = {0.0};
    int64_t n_points = 0;
    for (int32_t i = 0; i < order; ++i) {
        const double t = 0.5 * (nodes[i] + 1.0);
        const double wt = 0.5 * weights[i];
        double r = 0.0, dr = 0.0;
        if (compactified) {
            const double rem = 1.0 - t;
            r = lo + t / rem;
            dr = 1.0 / (rem * rem);
        } else {
            r = lo + (hi - lo) * t;
            dr = hi - lo;
        }
        const double radial_weight = r * r * wt * dr;
        const int32_t count = n_ang > 0 ? n_ang : 1;
        for (int32_t a = 0; a < count; ++a) {
            static const double radial_direction[3] = {1.0, 0.0, 0.0};
            const double *u = n_ang > 0 ? directions + 3u * (size_t)a : radial_direction;
            const double weight = radial_weight * (n_ang > 0 ? angular_weights[a] : 4.0 * AIM_PI);
            const double xyz[3] = {state->density->atom_xyz[0] + r * u[0],
                                   state->density->atom_xyz[1] + r * u[1],
                                   state->density->atom_xyz[2] + r * u[2]};
            double point[AIM_4C_ALLSPACE_N_VALUES];
            rc = aim_4c_allspace_point(state, xyz, point);
            if (rc != AIM_OK) break;
            for (int32_t k = 0; k < AIM_4C_ALLSPACE_N_VALUES; ++k) {
                aim_4c_allspace_kahan_add(weight * point[k], &sums[k], &corrections[k]);
            }
            if (n_points == INT64_MAX) { rc = AIM_ERR_RANGE; break; }
            ++n_points;
        }
        if (rc != AIM_OK) break;
    }
    free(nodes);
    free(weights);
    if (rc != AIM_OK) return rc;
    for (int32_t k = 0; k < AIM_4C_ALLSPACE_N_VALUES; ++k) integral[k] = sums[k];
    *n_points_out = n_points;
    return AIM_OK;
}

static int32_t aim_4c_allspace_order(
    aim_4c_allspace_state *state, int32_t order, int32_t angular_order,
    double integral[AIM_4C_ALLSPACE_N_VALUES], int32_t *angular_points_out, int64_t *n_points_out)
{
    const aim_wfx_4c_density *density = state->density;
    const double zeta = density->nuclear_zeta ? density->nuclear_zeta[0] : 0.0;
    const double core = zeta > 0.0 ? fmin(0.02, 8.0 / sqrt(zeta)) : 0.02;
    const double edges[] = {0.0, core, 0.1, 0.5, 2.0, 8.0, 24.0};
    double sums[AIM_4C_ALLSPACE_N_VALUES] = {0.0};
    double corrections[AIM_4C_ALLSPACE_N_VALUES] = {0.0};
    double *directions = NULL, *angular_weights = NULL;
    int32_t n_ang = 0, rc = AIM_OK;
    int64_t n_points = 0;
    if (angular_order > 0) {
        rc = aim_quad_s2_rule(NULL, angular_order, 1, &n_ang, &directions, &angular_weights);
        if (rc != AIM_OK) return rc;
    }
    for (size_t panel = 0; panel + 1u < sizeof(edges) / sizeof(edges[0]); ++panel) {
        double part[AIM_4C_ALLSPACE_N_VALUES];
        int64_t panel_points = 0;
        rc = aim_4c_allspace_panel(state, order, edges[panel], edges[panel + 1u], 0,
                                   directions, angular_weights, n_ang, part, &panel_points);
        if (rc != AIM_OK) goto done;
        if (panel_points > INT64_MAX - n_points) { rc = AIM_ERR_RANGE; goto done; }
        n_points += panel_points;
        for (int32_t k = 0; k < AIM_4C_ALLSPACE_N_VALUES; ++k) {
            aim_4c_allspace_kahan_add(part[k], &sums[k], &corrections[k]);
        }
    }
    {
        double tail[AIM_4C_ALLSPACE_N_VALUES];
        int64_t tail_points = 0;
        const size_t last = sizeof(edges) / sizeof(edges[0]) - 1u;
        rc = aim_4c_allspace_panel(state, order, edges[last], 0.0, 1,
                                   directions, angular_weights, n_ang, tail, &tail_points);
        if (rc != AIM_OK) goto done;
        if (tail_points > INT64_MAX - n_points) { rc = AIM_ERR_RANGE; goto done; }
        n_points += tail_points;
        for (int32_t k = 0; k < AIM_4C_ALLSPACE_N_VALUES; ++k) integral[k] = sums[k] + tail[k];
    }
    *angular_points_out = n_ang > 0 ? n_ang : 1;
    *n_points_out = n_points;
done:
    free(directions);
    free(angular_weights);
    return rc;
}

static int32_t aim_4c_allspace_is_radial(aim_4c_allspace_state *state, int32_t *radial_out)
{
    static const double radii[] = {0.03, 0.2, 1.0, 4.0};
    double *directions = NULL, *weights = NULL;
    int32_t n_ang = 0;
    int32_t rc = aim_quad_s2_rule(NULL, 86, 1, &n_ang, &directions, &weights);
    if (rc != AIM_OK) { free(directions); free(weights); return rc; }
    if (n_ang <= 0) { free(directions); free(weights); return AIM_ERR_RANGE; }
    int radial = 1;
    for (size_t ir = 0; ir < sizeof(radii) / sizeof(radii[0]); ++ir) {
        double reference[AIM_4C_ALLSPACE_N_VALUES];
        const double *u0 = directions;
        const double xyz0[3] = {state->density->atom_xyz[0] + radii[ir] * u0[0],
                                state->density->atom_xyz[1] + radii[ir] * u0[1],
                                state->density->atom_xyz[2] + radii[ir] * u0[2]};
        rc = aim_4c_allspace_point(state, xyz0, reference);
        if (rc != AIM_OK) break;
        double angular_weight_sum = 0.0;
        for (int32_t a = 0; a < n_ang; ++a) {
            const double *u = directions + 3u * (size_t)a;
            const double xyz[3] = {state->density->atom_xyz[0] + radii[ir] * u[0],
                                   state->density->atom_xyz[1] + radii[ir] * u[1],
                                   state->density->atom_xyz[2] + radii[ir] * u[2]};
            double point[AIM_4C_ALLSPACE_N_VALUES];
            rc = aim_4c_allspace_point(state, xyz, point);
            if (rc != AIM_OK) break;
            angular_weight_sum += weights[a];
            for (int32_t k = 0; k < AIM_4C_ALLSPACE_N_VALUES; ++k) {
                if (!aim_4c_allspace_close_scaled(point[k], reference[k], 2e-10, 2e-8)) radial = 0;
            }
        }
        if (rc != AIM_OK) break;
        if (!aim_4c_allspace_close_scaled(angular_weight_sum, 4.0 * AIM_PI, 2e-13, 2e-13)) {
            rc = AIM_ERR_PARSE;
            break;
        }
    }
    free(directions);
    free(weights);
    if (rc == AIM_OK) *radial_out = radial;
    return rc;
}

int32_t aim_wfx_4c_bie_allspace_field(
    const aim_wfx_4c_density *density, aim_4c_allspace_field_result *result_out)
{
    if (!density || !result_out) return AIM_ERR_ARG;
    aim_4c_allspace_state state;
    memset(&state, 0, sizeof(state));
    int32_t rc = aim_4c_allspace_state_init(&state, density);
    if (rc != AIM_OK) { aim_4c_allspace_state_free(&state); return rc; }

    int32_t spherical_radial = 0;
    rc = aim_4c_allspace_is_radial(&state, &spherical_radial);
    if (rc != AIM_OK) { aim_4c_allspace_state_free(&state); return rc; }

    static const int32_t orders[] = {12, 24, 48, 96};
    static const int32_t angular_orders[] = {14, 26, 50, 86};
    double previous[AIM_4C_ALLSPACE_N_VALUES] = {0.0};
    int have_previous = 0;
    int64_t total_points = 0;
    aim_4c_allspace_field_result result;
    memset(&result, 0, sizeof(result));
    for (size_t level = 0; level < sizeof(orders) / sizeof(orders[0]); ++level) {
        double current[AIM_4C_ALLSPACE_N_VALUES];
        int32_t angular_points = 0;
        int64_t n_points = 0;
        rc = aim_4c_allspace_order(&state, orders[level], spherical_radial ? 0 : angular_orders[level],
                                   current, &angular_points, &n_points);
        if (rc != AIM_OK) break;
        if (n_points > INT64_MAX - total_points) { rc = AIM_ERR_RANGE; break; }
        total_points += n_points;
        if (have_previous) {
            int converged = 1;
            for (int32_t k = 0; k < AIM_4C_ALLSPACE_N_VALUES; ++k) {
                result.error[k] = fabs(current[k] - previous[k]);
                if (result.error[k] > 2e-9 + 2e-9 * fabs(current[k])) converged = 0;
            }
            if (converged) {
                memcpy(result.value, current, sizeof(current));
                result.radial_order = orders[level];
                result.angular_points = angular_points;
                result.spherical_radial = spherical_radial;
                result.n_points = total_points;
                *result_out = result;
                aim_4c_allspace_state_free(&state);
                return AIM_OK;
            }
        }
        memcpy(previous, current, sizeof(current));
        have_previous = 1;
    }
    aim_4c_allspace_state_free(&state);
    return rc == AIM_OK ? AIM_ERR_CONVERGE : rc;
}
