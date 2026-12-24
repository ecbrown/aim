/*
 * aim_wfx_4c_allspace.c — Four-component Maxwell fields and bounded reference integrals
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
    aim_4c_field_plan plan;
    aim_4c_field_workspace work;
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

AIM_INTERNAL void aim_4c_field_plan_free(aim_4c_field_plan *plan)
{
    if (!plan) return;
    aim_4c_pair_transition_basis_free(&plan->basis);
    aim_4c_bie_engine_free(&plan->engine);
    memset(plan, 0, sizeof(*plan));
}

AIM_INTERNAL void aim_4c_field_workspace_free(aim_4c_field_workspace *work)
{
    if (!work) return;
    aim_4c_pair_transition_fields_free(&work->fields);
    free(work->source_scratch);
    free(work->kinetic_scratch);
    free(work->regional_profile);
    memset(work, 0, sizeof(*work));
}

/* The pair density is Gamma_pqrs = D_pq D_rs - D_ps D_rq + kappa_pqrs. The determinant part follows
 * from the selected 1-RDM alone. kappa is the cumulant that aim_wfx_4c.c forms on the active block
 * as the loaded exact 2-RDM minus that same determinant expression, so it is zero outside the
 * active spinors and for a determinant. Every contraction of the field kernel is linear in Gamma,
 * and aim_4c_pair_contract_fast streams kappa from the engine's nonzero list into each of them. */
AIM_INTERNAL int32_t aim_4c_field_pair_density_supported(const aim_wfx_4c_density *density)
{
    if (!density || density->pair_unavailable || density->xc_tier == AIM_XC_UNAVAILABLE ||
        density->n_prim_s <= 0 || density->n_active_spinors <= 0 ||
        !isfinite(density->electron_count) || density->electron_count < 0.0) return 0;
    if (!density->has_active_2rdm) {
        /* The same tiers that the pair kernel accepts without a cumulant: Hartree-only exactness
         * holds for at most one electron, and a determinant's exchange follows from D alone. */
        if (density->xc_tier != AIM_XC_NONE && density->xc_tier != AIM_XC_HF_EXCHANGE) return 0;
        if (density->xc_tier == AIM_XC_NONE && density->electron_count > 1.0 + 1e-12) return 0;
        return density->n_k2_act == 0 && !density->k2_act_spinors && !density->k2_cum_re &&
               !density->k2_cum_im;
    }
    if (density->xc_tier != AIM_XC_EXACT_2RDM || density->n_k2_act <= 0 ||
        density->n_k2_act > density->n_active_spinors || density->n_k2_act > (int32_t)UINT16_MAX + 1 ||
        !density->k2_act_spinors || !density->k2_cum_re || !density->k2_cum_im ||
        !isfinite(density->rdm2_trace)) return 0;
    for (int32_t u = 0; u < density->n_k2_act; ++u) {
        const int32_t p = density->k2_act_spinors[u];
        if (p < 0 || p >= density->n_active_spinors) return 0;
        for (int32_t v = 0; v < u; ++v)
            if (density->k2_act_spinors[v] == p) return 0;
    }
    return 1;
}

AIM_INTERNAL int32_t aim_4c_field_plan_init(aim_4c_field_plan *plan, const aim_wfx_4c_density *density)
{
    if (!plan || !density || plan->density) return AIM_ERR_ARG;
    const int32_t centers = density->n_atoms;
    if (centers <= 0 || centers > INT32_MAX / 3 || density->real_n_atoms != centers ||
        !density->atomic_Z || !density->atom_xyz || !density->real_atom_xyz || !density->center_role ||
        !aim_4c_field_pair_density_supported(density) ||
        !isfinite(density->c_light) || density->c_light <= 0.0 ||
        !isfinite(density->electron_count) || density->electron_count <= 0.0 ||
        !isfinite(density->rdm_trace) || fabs(density->rdm_trace - density->electron_count) > 1e-6 ||
        !aim_4c_field_operator_supported(density)) return AIM_ERR_UNSUPPORTED;

    /* Static field metadata may be present with exactly zero E/B/A/gauge values. Explicit RT/TD
     * source labels and a time-dependent frame series remain unsupported even at frame/time zero.
     * WFX/H5 carry no typed real-time bit for an unframed singleton snapshot, so a producer that
     * omits both frame provenance and an RT/TD state label cannot be distinguished from a static state. */
    if (density->em_london_giao || density->em_has_frames || density->em_time_dependent_state ||
        density->em_n_pulse_modes ||
        density->n_freq1 || density->n_freq2 || density->em_time_au != 0.0 ||
        density->em_time_step_index != 0 || density->em_frame_index != 0) return AIM_ERR_UNSUPPORTED;
    for (int k = 0; k < 3; ++k)
        if (density->em_efield[k] != 0.0 || density->em_bfield[k] != 0.0 ||
            density->em_vec_potential[k] != 0.0 || density->em_gauge_origin[k] != 0.0)
            return AIM_ERR_UNSUPPORTED;
    for (int32_t i = 0; i < centers; ++i) {
        const double zeta = density->nuclear_zeta ? density->nuclear_zeta[i] : 0.0;
        const double *x = density->atom_xyz + 3 * i;
        if (density->center_role[i] != AIM_CENTER_NUCLEUS || !isfinite(density->atomic_Z[i]) ||
            density->atomic_Z[i] <= 0.0 || !aim_coords_ok(x, 3) || !isfinite(zeta) || zeta < 0.0)
            return AIM_ERR_UNSUPPORTED;
        for (int k = 0; k < 3; ++k) {
            if (density->nuclear_vel && density->nuclear_vel[3 * i + k] != 0.0) return AIM_ERR_UNSUPPORTED;
            if (density->real_atom_xyz[3 * i + k] != x[k]) return AIM_ERR_UNSUPPORTED;
        }
        for (int32_t j = 0; j < i; ++j) {
            const double *y = density->atom_xyz + 3 * j;
            if (x[0] == y[0] && x[1] == y[1] && x[2] == y[2]) return AIM_ERR_RANGE;
        }
    }

    plan->density = density;
    int32_t rc = aim_wfx_4c_density_as_source(density, &plan->source);
    if (rc == AIM_OK)
        rc = aim_wfx_4c_density_as_kinetic_source(density, &plan->kinetic_eval, &plan->kinetic_scratch);
    if (rc == AIM_OK && (plan->source.n_scratch <= 0 || plan->kinetic_scratch <= 0 ||
        (uint64_t)plan->source.n_scratch > SIZE_MAX / sizeof(double) ||
        (uint64_t)plan->kinetic_scratch > SIZE_MAX / sizeof(double))) rc = AIM_ERR_RANGE;
    if (rc == AIM_OK)
        rc = aim_4c_bie_engine_build(density, AIM_4C_BIE_COULOMB | AIM_4C_BIE_GAUNT | AIM_4C_BIE_BREIT,
                                     &plan->engine);
    if (rc == AIM_OK && (!plan->engine.d_dense_re || !plan->engine.d_dense_im)) rc = AIM_ERR_UNSUPPORTED;
    if (rc == AIM_OK && density->has_active_2rdm) {
        /* The engine must carry exactly the loaded cumulant: its active dimension and every nonzero
         * entry (an index into the active map and a finite value). A refusal here is at plan time;
         * a cumulant that the kernel could not stream is never replaced by its determinant part. */
        const aim_4c_bie_engine *eng = &plan->engine;
        if (eng->n_k2_act != density->n_k2_act || (eng->n_k2_nz > 0u && !eng->k2_nz)) rc = AIM_ERR_PARSE;
        for (size_t nz = 0u; rc == AIM_OK && nz < eng->n_k2_nz; ++nz) {
            const aim_4c_k2_nz *k = &eng->k2_nz[nz];
            if ((int32_t)k->u >= density->n_k2_act || (int32_t)k->v >= density->n_k2_act ||
                (int32_t)k->x >= density->n_k2_act || (int32_t)k->y >= density->n_k2_act ||
                !isfinite(k->lr) || !isfinite(k->li)) rc = AIM_ERR_PARSE;
        }
    }
    if (rc == AIM_OK) rc = aim_4c_pair_transition_basis_build(density, &plan->basis);
    if (rc == AIM_OK) aim_4c_pair_transition_basis_prepare(&plan->basis, SIZE_MAX);
    if (rc == AIM_OK) rc = aim_4c_fast_select(density, &plan->basis);
    if (rc == AIM_OK && plan->basis.fast && plan->basis.fast_primary)
        rc = aim_4c_fast_jet_enable(plan->basis.fast, &plan->basis, plan->engine.d_checked && plan->engine.d_is_identity &&
                                                                      !density->has_active_2rdm);
    if (rc != AIM_OK) aim_4c_field_plan_free(plan);
    return rc;
}

AIM_INTERNAL int32_t aim_4c_field_workspace_init(aim_4c_field_workspace *work, const aim_4c_field_plan *plan)
{
    if (!work || !plan || !plan->density || work->plan) return AIM_ERR_ARG;
    int32_t rc = aim_4c_pair_transition_fields_init(plan->density->n_active_spinors, &work->fields);
    if (rc != AIM_OK) return rc;
    if (plan->basis.fast) {
        rc = aim_4c_fast_work_create(plan->basis.fast, &work->fields.fast_work);
        if (rc != AIM_OK) {
            aim_4c_pair_transition_fields_free(&work->fields);
            return rc;
        }
    }
    /* The per-worker radial cache (1 MiB cap) belongs to the legacy engine only; the fast engine keeps none. */
    if (!(plan->basis.fast && plan->basis.fast_primary))
        aim_4c_pair_transition_fields_prepare_radial(&work->fields, plan->density);
    work->source_scratch = (double *)calloc((size_t)plan->source.n_scratch, sizeof(double));
    work->kinetic_scratch = (double *)calloc((size_t)plan->kinetic_scratch, sizeof(double));
    if (!work->source_scratch || !work->kinetic_scratch) {
        aim_4c_field_workspace_free(work);
        return AIM_ERR_NOMEM;
    }
    work->plan = plan;
    return AIM_OK;
}

static void aim_4c_allspace_state_free(aim_4c_allspace_state *state)
{
    aim_4c_field_workspace_free(&state->work);
    aim_4c_field_plan_free(&state->plan);
}

static int32_t aim_4c_allspace_state_init(
    aim_4c_allspace_state *state, const aim_wfx_4c_density *density, int32_t centers)
{
    if (!state || !density) return AIM_ERR_ARG;
    if (density->n_atoms != centers || (centers != 1 && centers != 2)) return AIM_ERR_UNSUPPORTED;
    if (centers == 2 && (!density->atomic_Z || density->atomic_Z[0] != density->atomic_Z[1] ||
        (density->nuclear_zeta && (density->nuclear_zeta[0] != 0.0 || density->nuclear_zeta[1] != 0.0)) ||
        density->n_active_spinors != 2 || density->n_prims > 48 ||
        density->xc_tier != AIM_XC_HF_EXCHANGE || strcmp(density->hamiltonian, "4C-DCB") != 0))
        return AIM_ERR_UNSUPPORTED;
    int32_t rc = aim_4c_field_plan_init(&state->plan, density);
    if (rc != AIM_OK) return rc;
    if (centers == 2) {
        for (int i = 0; i < 4; ++i) {
            if (state->plan.engine.d_dense_re[i] != (i == 0 || i == 3 ? 1.0 : 0.0) ||
                state->plan.engine.d_dense_im[i] != 0.0) return AIM_ERR_UNSUPPORTED;
        }
    }
    return aim_4c_field_workspace_init(&state->work, &state->plan);
}

static int32_t aim_4c_allspace_onebody_expectation(
    const aim_4c_field_plan *plan, const aim_4c_pair_complex *matrix, double *value_out)
{
    if (!plan || !plan->density || !plan->engine.d_dense_re || !plan->engine.d_dense_im || !matrix || !value_out)
        return AIM_ERR_ARG;
    const size_t n = (size_t)plan->density->n_active_spinors;
    if (n == 0u || n > SIZE_MAX / n) return AIM_ERR_RANGE;
    double real = 0.0, real_c = 0.0, imag = 0.0, imag_c = 0.0;
    if (plan->engine.d_checked && plan->engine.d_is_identity) {
        for (size_t p = 0u; p < n; ++p) {
            const size_t pp = p * n + p;
            const double mr = matrix[pp].re;
            const double mi = matrix[pp].im;
            if (!isfinite(mr) || !isfinite(mi)) return AIM_ERR_RANGE;
            aim_4c_allspace_kahan_add(mr, &real, &real_c);
            aim_4c_allspace_kahan_add(mi, &imag, &imag_c);
        }
    } else {
        for (size_t pq = 0; pq < n * n; ++pq) {
            const double dr = plan->engine.d_dense_re[pq];
            const double di = plan->engine.d_dense_im[pq];
            if (!isfinite(dr) || !isfinite(di)) return AIM_ERR_RANGE;
            if (dr == 0.0 && di == 0.0) continue;
            const double mr = matrix[pq].re;
            const double mi = matrix[pq].im;
            if (!isfinite(mr) || !isfinite(mi)) return AIM_ERR_RANGE;
            aim_4c_allspace_kahan_add(dr * mr - di * mi, &real, &real_c);
            aim_4c_allspace_kahan_add(dr * mi + di * mr, &imag, &imag_c);
        }
    }
    if (!isfinite(real) || !isfinite(imag)) return AIM_ERR_RANGE;
    if (fabs(imag) > 512.0 * DBL_EPSILON * fmax(1.0, fabs(real))) return AIM_ERR_PARSE;
    *value_out = real;
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_4c_field_point_ext(
    const aim_4c_field_plan *plan, aim_4c_field_workspace *work, const double xyz[3],
    double values[AIM_4C_ALLSPACE_N_VALUES], double *nn_out, double electron_field_out[3])
{
    if (!plan || !plan->density || !work || work->plan != plan || !xyz || !values) return AIM_ERR_ARG;
    const aim_wfx_4c_density *density = plan->density;
    double rho = NAN, kinetic = NAN, kinetic_unused = NAN;
    int32_t rc = AIM_OK;
    if (!aim_wfx_4c_try_eval_with_kinetic(&plan->source, plan->kinetic_eval, (void *)density,
                                          xyz, 0, work->kinetic_scratch,
                                          &rho, NULL, NULL, &kinetic, &kinetic_unused, &rc)) {
        rc = plan->source.eval(plan->source.user, xyz, 0, work->source_scratch, &rho, NULL, NULL);
        if (rc == AIM_OK)
            rc = plan->kinetic_eval((void *)density, xyz, work->kinetic_scratch, &kinetic, &kinetic_unused);
    }
    if (rc != AIM_OK) return rc;
    /* A legacy-primary plan whose Hermiticity or contraction gate refuses a point retries it once with the fast engine; the
     * retry is counted and named by the caller (AIM_ERR_PARSE is the code of both gates). */
    const int can_retry = plan->basis.fast && plan->basis.fast_retry && !plan->basis.fast_primary && work->fields.fast_work;
    int retried = 0;
    rc = aim_4c_pair_transition_fields_at(density, &plan->basis, xyz, &work->fields);
    if (rc == AIM_ERR_PARSE && can_retry) {
        rc = aim_4c_pair_transition_fields_fast_at(density, &plan->basis, xyz, &work->fields);
        retried = 1;
    }
    if (rc != AIM_OK) return rc;
    aim_4c_pair_field_result pair;
    rc = aim_4c_pair_transition_field_contract_ext(&plan->engine, &work->fields, 0, &pair);
    if (rc == AIM_ERR_PARSE && can_retry && !retried) {
        rc = aim_4c_pair_transition_fields_fast_at(density, &plan->basis, xyz, &work->fields);
        if (rc == AIM_OK) rc = aim_4c_pair_transition_field_contract_ext(&plan->engine, &work->fields, 0, &pair);
        retried = 1;
    }
    if (rc != AIM_OK) return rc;
    if (retried) aim_4c_fast_note_retry(work->fields.fast_work);

    const size_t n = (size_t)density->n_active_spinors;
    if (n == 0u || n > SIZE_MAX / n) return AIM_ERR_RANGE;
    const size_t n2 = n * n;
    const aim_4c_pair_complex *charge = work->fields.values +
        (size_t)AIM_4C_PAIR_TRANSITION_CHARGE_SOURCE * n2;
    const aim_4c_pair_complex *electric[3];
    for (int32_t axis = 0; axis < 3; ++axis) {
        electric[axis] = work->fields.values +
            ((size_t)AIM_4C_PAIR_TRANSITION_ELECTRIC_X + (size_t)axis) * n2;
    }
    double electron_charge = NAN, electron_field[3] = {NAN, NAN, NAN};
    rc = aim_4c_allspace_onebody_expectation(plan, charge, &electron_charge);
    if (rc != AIM_OK) return rc;
    for (int32_t axis = 0; axis < 3; ++axis) {
        rc = aim_4c_allspace_onebody_expectation(plan, electric[axis], &electron_field[axis]);
        if (rc != AIM_OK) return rc;
    }
    if (!isfinite(rho) || !isfinite(kinetic) ||
        !aim_4c_allspace_close_scaled(-electron_charge, rho, 2e-12, 2e-11)) return AIM_ERR_PARSE;

    /* The host uses the declared nuclear distribution in the attraction and Z_i Z_j/R_ij
     * in the repulsion. Dot each point field into the sum of its predecessors to include
     * every i<j once, without forming or subtracting any squared self-field. */
    double nuclear_phi = 0.0, cross = 0.0, nn = 0.0, previous[3] = {0.0};
    double phi_c = 0.0, cross_c = 0.0, nn_c = 0.0, previous_c[3] = {0.0};
    for (int i = 0; i < density->n_atoms; ++i) {
        const double *center = density->atom_xyz + 3 * i;
        const double x[3] = {xyz[0] - center[0], xyz[1] - center[1], xyz[2] - center[2]};
        const double r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
        const double r = sqrt(r2);
        const double zeta = density->nuclear_zeta ? density->nuclear_zeta[i] : 0.0;
        /* A finite Gaussian attraction is regular at its centre. For two
         * or more nuclei the host point-pair NN field still has a puncture. */
        if (!isfinite(r) || (r == 0.0 && (!(zeta > 0.0) || density->n_atoms > 1))) return AIM_ERR_RANGE;
        const double z = density->atomic_Z[i];
        const double phi = zeta > 0.0 ? aim_nuclear_gaussian_potential(z, zeta, r) : z / r;
        aim_4c_allspace_kahan_add(phi, &nuclear_phi, &phi_c);
        const double point_factor = r > 0.0 ? z / (r2 * r) : 0.0;
        const double factor = zeta > 0.0 ? aim_nuclear_gaussian_field_factor(z, zeta, r) : point_factor;
        for (int k = 0; k < 3; ++k) {
            aim_4c_allspace_kahan_add(x[k] * factor * electron_field[k], &cross, &cross_c);
            if (density->n_atoms > 1) {
                const double f = x[k] * point_factor;
                aim_4c_allspace_kahan_add(previous[k] * f, &nn, &nn_c);
                aim_4c_allspace_kahan_add(f, &previous[k], &previous_c[k]);
            }
        }
    }
    if (!isfinite(nuclear_phi) || !isfinite(cross) || !isfinite(nn)) return AIM_ERR_RANGE;
    if (electron_field_out) memcpy(electron_field_out, electron_field, 3u * sizeof(double));
    const double point[AIM_4C_ALLSPACE_N_VALUES] = {
        [AIM_4C_ALLSPACE_N] = rho,
        [AIM_4C_ALLSPACE_T_DIRAC_SIGNED] = kinetic,
        [AIM_4C_ALLSPACE_VNE_ENDPOINT] = -rho * nuclear_phi,
        [AIM_4C_ALLSPACE_VNE_FIELD] = cross / (4.0 * AIM_PI),
        [AIM_4C_ALLSPACE_C_ENDPOINT] = pair.coulomb.endpoint,
        [AIM_4C_ALLSPACE_C_VOLUME] = pair.coulomb.volume,
        [AIM_4C_ALLSPACE_G_ENDPOINT] = pair.gaunt.endpoint,
        [AIM_4C_ALLSPACE_G_VOLUME] = pair.gaunt.volume,
        [AIM_4C_ALLSPACE_R_ENDPOINT] = pair.retardation.endpoint,
        [AIM_4C_ALLSPACE_R_VOLUME] = pair.retardation.volume,
        [AIM_4C_ALLSPACE_B_ENDPOINT] = pair.breit.endpoint,
        [AIM_4C_ALLSPACE_B_VOLUME] = pair.breit.volume
    };
    if (!aim_all_finite(point, AIM_4C_ALLSPACE_N_VALUES)) return AIM_ERR_RANGE;
    memcpy(values, point, sizeof(point));
    if (nn_out) *nn_out = nn / (4.0 * AIM_PI);
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_4c_field_point(
    const aim_4c_field_plan *plan, aim_4c_field_workspace *work, const double xyz[3],
    double values[AIM_4C_ALLSPACE_N_VALUES], double *nn_out)
{
    return aim_4c_field_point_ext(plan, work, xyz, values, nn_out, NULL);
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
            const double xyz[3] = {state->plan.density->atom_xyz[0] + r * u[0],
                                   state->plan.density->atom_xyz[1] + r * u[1],
                                   state->plan.density->atom_xyz[2] + r * u[2]};
            double point[AIM_4C_ALLSPACE_N_VALUES];
            rc = aim_4c_field_point(&state->plan, &state->work, xyz, point, NULL);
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
    const aim_wfx_4c_density *density = state->plan.density;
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
        const double xyz0[3] = {state->plan.density->atom_xyz[0] + radii[ir] * u0[0],
                                state->plan.density->atom_xyz[1] + radii[ir] * u0[1],
                                state->plan.density->atom_xyz[2] + radii[ir] * u0[2]};
        rc = aim_4c_field_point(&state->plan, &state->work, xyz0, reference, NULL);
        if (rc != AIM_OK) break;
        double angular_weight_sum = 0.0;
        for (int32_t a = 0; a < n_ang; ++a) {
            const double *u = directions + 3u * (size_t)a;
            const double xyz[3] = {state->plan.density->atom_xyz[0] + radii[ir] * u[0],
                                   state->plan.density->atom_xyz[1] + radii[ir] * u[1],
                                   state->plan.density->atom_xyz[2] + radii[ir] * u[2]};
            double point[AIM_4C_ALLSPACE_N_VALUES];
            rc = aim_4c_field_point(&state->plan, &state->work, xyz, point, NULL);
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
    int32_t rc = aim_4c_allspace_state_init(&state, density, 1);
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
                result.n_regions = 1;
                memcpy(result.region[0].value, result.value, sizeof(result.value));
                memcpy(result.region[0].error, result.error, sizeof(result.error));
                /* The selected operator and molecular dipole are resolved by the project. */
                result.region[0].V_BIE = result.region[0].E_BIE = NAN;
                for (int k = 0; k < 3; ++k)
                    result.region[0].dipole[k] = result.region[0].dipole_error[k] = NAN;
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

/* A symmetry plane is a conditional geometry for the two-centre route. The
 * occupied-space certificate, topology search and independent jet checks must
 * all agree. The project verifies the native operator before reaching here. */
typedef struct aim_4c_mirror_frame {
    double mid[3], axis[3], perp[3], a;
} aim_4c_mirror_frame;

static double aim_4c_mirror_dot(const double *x, const double *y)
{
    return x[0] * y[0] + x[1] * y[1] + x[2] * y[2];
}

/* For on-axis s,p primitives, each transition source has azimuthal order <= 2.
 * Isotropic convolution preserves it. A gradient raises it by at most one and
 * a Hessian by at most two, so the integrated scalars have order <= 6. An
 * orbital-certified rotation through pi/4 suffices for the 2*pi factor. */
static int32_t aim_4c_mirror_frame_init(
    const aim_ctx *ctx, const aim_4c_allspace_state *state, aim_4c_mirror_frame *frame,
    aim_4c_allspace_field_result *result)
{
    const aim_wfx_4c_density *d = state->plan.density;
    const aim_sym_state *sym = aim_sym_state_installed(ctx);
    if (!sym || aim_sym_mode(ctx) != AIM_SYM_MODE_AUTO || sym->kind != AIM_SYM_KIND_4C ||
        sym->object != d || sym->certificate_kind != AIM_SYM_CERT_ORBITAL ||
        !(sym->tols.state_tol > 0.0) || !isfinite(sym->tols.state_tol) ||
        !(sym->worst_kept_ratio * sym->tols.state_tol <= 1e-8) ||
        !aim_4c_allspace_close_scaled(d->electron_count, 2.0, 1e-11, 0.0) ||
        !aim_4c_allspace_close_scaled(d->rdm_trace, 2.0, 1e-11, 0.0))
        return AIM_ERR_UNSUPPORTED;
    for (int32_t i = 0; i < d->n_prims; ++i) {
        const aim_prim_term *p = &d->terms[i];
        int on_left = 1, on_right = 1;
        for (int k = 0; k < 3; ++k) {
            if (p->center[k] != d->atom_xyz[k]) on_left = 0;
            if (p->center[k] != d->atom_xyz[k + 3]) on_right = 0;
        }
        if ((!on_left && !on_right) || p->exp_xyz[0] + p->exp_xyz[1] + p->exp_xyz[2] > 1)
            return AIM_ERR_UNSUPPORTED;
    }

    aim_sym_group group;
    int32_t rc = aim_sym_get_source_installed(ctx, &state->plan.source, &group);
    if (rc != AIM_OK) return rc;
    double *e = frame->axis;
    int mirror = 0, axial = 0;
    if (aim_sym_pair_is_mirror_equivalent(&group, d->atom_xyz, 0, 1, e, frame->mid)) {
        for (int32_t i = 0; i < group.n_ops; ++i) {
            const aim_sym_op *op = &group.ops[i];
            int reflection = op->is_mirror && op->atom_perm && op->atom_perm[0] == 1 && op->atom_perm[1] == 0;
            int rotation = op->det > 0.0 && fabs(op->R[0] + op->R[4] + op->R[8] - 1.0 - sqrt(2.0)) < 1e-12;
            for (int j = 0; j < 3; ++j) {
                if (!(fabs(aim_4c_mirror_dot(op->R + 3 * j, e) - e[j]) < 1e-12)) rotation = 0;
                for (int k = 0; k < 3; ++k) {
                    const double expected = (j == k ? 1.0 : 0.0) - 2.0 * e[j] * e[k];
                    if (!(fabs(op->R[3 * j + k] - expected) < 1e-12)) reflection = 0;
                }
            }
            if (reflection) mirror = 1;
            if (rotation) axial = 1;
        }
    }
    aim_sym_group_free(&group);
    if (!mirror || !axial) return AIM_ERR_UNSUPPORTED;
    result->orbital_tolerance = sym->tols.state_tol;
    double diff[3];
    int least = 0;
    for (int j = 0; j < 3; ++j) {
        diff[j] = d->atom_xyz[j + 3] - d->atom_xyz[j];
        if (fabs(e[j]) < fabs(e[least])) least = j;
    }
    frame->a = 0.5 * sqrt(aim_4c_mirror_dot(diff, diff));
    if (!(frame->a > 0.0 && frame->a < 2.0)) return AIM_ERR_UNSUPPORTED;
    const double len = sqrt(1.0 - e[least] * e[least]);
    for (int j = 0; j < 3; ++j)
        frame->perp[j] = ((j == least ? 1.0 : 0.0) - e[least] * e[j]) / len;
    return AIM_OK;
}

static void aim_4c_mirror_xyz(const aim_4c_mirror_frame *frame, double z, double s, double *x)
{
    for (int k = 0; k < 3; ++k) x[k] = frame->mid[k] + z * frame->axis[k] + s * frame->perp[k];
}

static int32_t aim_4c_mirror_geometry(
    aim_4c_allspace_state *state, const aim_4c_mirror_frame *frame, const aim_cp *cp,
    const aim_cp_search_report *report, aim_4c_allspace_field_result *result)
{
    const aim_wfx_4c_density *d = state->plan.density;
    const double *e = frame->axis;
    if (report->status_flags || report->n_found != 3 || report->n_written != 3 || report->euler != 1 ||
        report->n_degenerate || report->n_local_test_failed || report->counts_nbrc[0] != 2 ||
        report->counts_nbrc[1] != 1 || report->counts_nbrc[2] != 0 || report->counts_nbrc[3] != 0)
        return AIM_ERR_UNSUPPORTED;
    double left = NAN, right = NAN, saddle = NAN;
    for (int i = 0; i < 3; ++i) {
        double v[3];
        for (int k = 0; k < 3; ++k) v[k] = cp[i].xyz[k] - frame->mid[k];
        const double z = aim_4c_mirror_dot(v, e);
        for (int k = 0; k < 3; ++k) v[k] -= z * e[k];
        if (cp[i].rank != 3 || !(aim_4c_mirror_dot(v, v) < 1e-14)) return AIM_ERR_UNSUPPORTED;
        if (cp[i].type == AIM_CP_BOND && fabs(z) < 1e-7) saddle = z;
        if (cp[i].type == AIM_CP_ATTRACTOR && z < -1e-6) left = z;
        if (cp[i].type == AIM_CP_ATTRACTOR && z > 1e-6) right = z;
    }
    if (!(left < saddle && saddle < right && fabs(left + right) <= 1e-7)) return AIM_ERR_UNSUPPORTED;

    const aim_density_source *src = &state->plan.source;
    double x[3], rho, grad[3], hess[9], he[3], hp[3];
    aim_4c_mirror_xyz(frame, saddle, 0.0, x);
    int32_t rc = src->eval(src->user, x, 2, state->work.source_scratch, &rho, grad, hess);
    if (rc != AIM_OK) return rc;
    for (int k = 0; k < 3; ++k) {
        he[k] = aim_4c_mirror_dot(hess + 3 * k, e);
        hp[k] = aim_4c_mirror_dot(hess + 3 * k, frame->perp);
    }
    if (!(aim_4c_mirror_dot(e, he) > 0.0 && aim_4c_mirror_dot(frame->perp, hp) < 0.0))
        return AIM_ERR_UNSUPPORTED;

    /* These numerical guards do not prove absence of undetected critical points. */
    for (int i = 1; i < 32; ++i) {
        const double f = (double)i / 32.0;
        for (int side = 0; side < 2; ++side) {
            const double z = saddle + f * ((side == 0 ? left : right) - saddle);
            aim_4c_mirror_xyz(frame, z, 0.0, x);
            rc = src->eval(src->user, x, 1, state->work.source_scratch, &rho, grad, NULL);
            if (rc != AIM_OK) return rc;
            const double gz = aim_4c_mirror_dot(grad, e);
            for (int k = 0; k < 3; ++k) grad[k] -= gz * e[k];
            if (!(rho > 0.0 && gz * (z - saddle) > 0.0 &&
                  sqrt(aim_4c_mirror_dot(grad, grad)) < 1e-8 * rho)) return AIM_ERR_UNSUPPORTED;
        }
        aim_4c_mirror_xyz(frame, 8.0 * f - 4.0, 0.125 + f, x);
        rc = src->eval(src->user, x, 1, state->work.source_scratch, &rho, grad, NULL);
        if (rc != AIM_OK) return rc;
        if (!(rho > 0.0 && aim_4c_mirror_dot(grad, frame->perp) < 0.0)) return AIM_ERR_UNSUPPORTED;
    }
    const double radii[] = {0.0, 0.3, 1.0, 4.0, 16.0};
    for (size_t i = 0; i < sizeof(radii) / sizeof(radii[0]); ++i) {
        aim_4c_mirror_xyz(frame, 0.0, radii[i], x);
        rc = src->eval(src->user, x, 1, state->work.source_scratch, &rho, grad, NULL);
        if (rc != AIM_OK) return rc;
        const double normal_grad = fabs(aim_4c_mirror_dot(grad, e));
        if (!(normal_grad <= 2e-9)) return AIM_ERR_UNSUPPORTED;
        result->plane_max_abs_grad = fmax(result->plane_max_abs_grad, normal_grad);
        aim_4c_pair_field_result pair;
        rc = aim_4c_pair_transition_fields_at(d, &state->plan.basis, x, &state->work.fields);
        if (rc == AIM_OK) rc = aim_4c_pair_transition_field_contract(&state->plan.engine, &state->work.fields, &pair);
        if (rc != AIM_OK) return rc;
        double electronic[3];
        for (int k = 0; k < 3; ++k) {
            rc = aim_4c_allspace_onebody_expectation(&state->plan, state->work.fields.values +
                4u * (size_t)(AIM_4C_PAIR_TRANSITION_ELECTRIC_X + k), &electronic[k]);
            if (rc != AIM_OK) return rc;
        }
        /* Nuclear normal fields cancel exactly on this plane. */
        const double ne = 2.0 * d->atomic_Z[0] * aim_4c_mirror_dot(electronic, e) / hypot(radii[i], frame->a);
        const double normal[] = {ne, aim_4c_mirror_dot(pair.coulomb.flux, e), aim_4c_mirror_dot(pair.gaunt.flux, e),
                                 aim_4c_mirror_dot(pair.retardation.flux, e), aim_4c_mirror_dot(pair.breit.flux, e)};
        for (size_t j = 0; j < sizeof(normal) / sizeof(normal[0]); ++j) {
            if (!(fabs(normal[j]) <= 2e-9)) return AIM_ERR_UNSUPPORTED;
            result->plane_max_abs_flux = fmax(result->plane_max_abs_flux, fabs(normal[j]));
        }
    }
    return AIM_OK;
}

/* On a shell around nucleus 0 the half-space is mu <= min(1,a/r).
 * Open Gauss rules avoid both the puncture and the t=1/r endpoint. */
enum {
    AIM_4C_MIRROR_NN = AIM_4C_ALLSPACE_N_VALUES,
    AIM_4C_MIRROR_DIPOLE,
    AIM_4C_MIRROR_COUNT
};

static int32_t aim_4c_mirror_order(
    aim_4c_allspace_state *state, const aim_4c_mirror_frame *frame, int32_t order,
    double integral[AIM_4C_MIRROR_COUNT], double *exterior_nn)
{
    const double a = frame->a;
    const double edges[] = {0.0, a, 2.0 * a, 4.0 * a, 8.0};
    double *nodes = NULL, *weights = NULL;
    int32_t rc = aim_quad_sample_gauss_n(order, &nodes, &weights);
    if (rc != AIM_OK) return rc;
    double corr[AIM_4C_MIRROR_COUNT] = {0.0}, tail_corr = 0.0;
    memset(integral, 0, AIM_4C_MIRROR_COUNT * sizeof(double));
    *exterior_nn = 0.0;
    for (size_t k = 0; k < sizeof(edges) / sizeof(edges[0]); ++k) {
        const int tail = k + 1u == sizeof(edges) / sizeof(edges[0]);
        const double span = tail ? 1.0 / edges[k] : edges[k + 1u] - edges[k];
        for (int32_t i = 0; i < order; ++i) {
            const double t = 0.5 * (1.0 + nodes[i]) * span;
            const double r = tail ? 1.0 / t : edges[k] + t;
            const double jac = r * r * (tail ? r * r : 1.0);
            const double width = 1.0 + fmin(1.0, a / r);
            const double shell = 0.5 * AIM_PI * width * span * weights[i] * jac;
            for (int32_t j = 0; j < order; ++j) {
                const double mu = 0.5 * width * (1.0 + nodes[j]) - 1.0;
                double xyz[3];
                aim_4c_mirror_xyz(frame, r * mu - a, r * sqrt(1.0 - mu * mu), xyz);
                double point[AIM_4C_MIRROR_COUNT];
                rc = aim_4c_field_point(&state->plan, &state->work, xyz, point, &point[AIM_4C_MIRROR_NN]);
                if (rc != AIM_OK) goto done;
                point[AIM_4C_MIRROR_DIPOLE] = -r * mu * point[AIM_4C_ALLSPACE_N];
                const double w = shell * weights[j];
                for (int l = 0; l < AIM_4C_MIRROR_COUNT; ++l)
                    aim_4c_allspace_kahan_add(w * point[l], &integral[l], &corr[l]);
                if (tail) aim_4c_allspace_kahan_add(w * point[AIM_4C_MIRROR_NN], exterior_nn, &tail_corr);
            }
        }
    }
done:
    free(nodes);
    free(weights);
    return rc;
}

static int32_t aim_4c_mirror_integrate(
    aim_4c_allspace_state *state, const aim_4c_mirror_frame *frame, aim_4c_allspace_field_result *result)
{
    const aim_wfx_4c_density *d = state->plan.density;
    const double charge_product = d->atomic_Z[0] * d->atomic_Z[1];
    double previous[AIM_4C_MIRROR_COUNT] = {0.0};
    double v[AIM_4C_MIRROR_COUNT], err[AIM_4C_MIRROR_COUNT];
    for (int32_t order = 8; order <= 64; order *= 2) {
        double tail = 0.0;
        int32_t rc = aim_4c_mirror_order(state, frame, order, v, &tail);
        if (rc != AIM_OK) return rc;
        result->n_points += 5 * order * order;
        int converged = order > 8;
        for (int j = 0; j < AIM_4C_MIRROR_COUNT; ++j) {
            const double tol = (j >= AIM_4C_ALLSPACE_G_ENDPOINT && j <= AIM_4C_ALLSPACE_B_VOLUME) ? 2e-11 : 2e-9;
            err[j] = fabs(v[j] - previous[j]);
            if (!isfinite(v[j]) || !isfinite(err[j])) return AIM_ERR_RANGE;
            previous[j] = v[j];
            if (err[j] > tol * (1.0 + fabs(v[j]))) converged = 0;
        }
        if (!converged) continue;

        /* The angular integral of the distant unit charge's radial field over
         * the clipped shell is (1-a/r)/r^2. Azimuthal normalization gives 1/2. */
        const double exact_tail = charge_product * (0.5 / 8.0 - 0.25 * frame->a / (8.0 * 8.0));
        const double reference_nn = charge_product / (2.0 * frame->a);
        if (!aim_4c_allspace_close_scaled(tail, exact_tail, 2e-10, 0.0) ||
            !aim_4c_allspace_close_scaled(v[AIM_4C_MIRROR_NN], 0.5 * reference_nn,
                                           2.5e-8 + 8.0 * err[AIM_4C_MIRROR_NN], 0.0)) return AIM_ERR_CONVERGE;
        /* The reciprocal half of the NE endpoint is evaluated at the owned point
         * nucleus. Its singular nuclear field is never sampled. */
        rc = aim_4c_pair_transition_fields_at(d, &state->plan.basis, d->atom_xyz, &state->work.fields);
        if (rc != AIM_OK) return rc;
        double phi_e = NAN;
        rc = aim_4c_allspace_onebody_expectation(&state->plan, state->work.fields.values +
            4u * AIM_4C_PAIR_TRANSITION_CHARGE_POTENTIAL, &phi_e);
        if (rc != AIM_OK) return rc;
        const double qne = 0.5 * (v[AIM_4C_ALLSPACE_VNE_ENDPOINT] + d->atomic_Z[0] * phi_e);
        if (!aim_4c_allspace_close_scaled(qne, v[AIM_4C_ALLSPACE_VNE_FIELD], 1e-8, 0.0) ||
            !aim_4c_allspace_close_scaled(v[AIM_4C_ALLSPACE_B_VOLUME],
                v[AIM_4C_ALLSPACE_G_VOLUME] + v[AIM_4C_ALLSPACE_R_VOLUME], 2e-11, 2e-10))
            return AIM_ERR_CONVERGE;

        result->n_regions = 2;
        result->radial_order = order;
        result->angular_points = order;
        result->reference_V_nn = reference_nn;
        result->exterior_V_nn = tail;
        result->symmetric_V_ne = qne;
        for (int i = 0; i < 2; ++i) {
            aim_h5_4c_field_region *row = &result->region[i];
            row->atom_index = i;
            for (int k = 0; k < AIM_4C_ALLSPACE_N_VALUES; ++k) {
                row->value[k] = v[k];
                row->error[k] = err[k];
                result->value[k] += v[k];
                result->error[k] += err[k];
            }
            for (int j = 0; j < 3; ++j) {
                row->dipole[j] = (i == 0 ? 1.0 : -1.0) * frame->axis[j] * v[AIM_4C_MIRROR_DIPOLE];
                row->dipole_error[j] = fabs(frame->axis[j]) * err[AIM_4C_MIRROR_DIPOLE];
            }
            row->V_nn_field = v[AIM_4C_MIRROR_NN];
            row->V_nn_error = err[AIM_4C_MIRROR_NN];
            row->V_BIE = v[AIM_4C_ALLSPACE_VNE_FIELD] + row->V_nn_field +
                         v[AIM_4C_ALLSPACE_C_VOLUME] + v[AIM_4C_ALLSPACE_B_VOLUME];
            row->E_BIE = v[AIM_4C_ALLSPACE_T_DIRAC_SIGNED] + row->V_BIE;
            result->V_nn_field += row->V_nn_field;
            result->V_nn_error += row->V_nn_error;
        }
        return AIM_OK;
    }
    return AIM_ERR_CONVERGE;
}

AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_wfx_4c_bie_mirror_field(
    const aim_ctx *ctx, const aim_wfx_4c_density *density, const aim_cp *cps,
    const aim_cp_search_report *report, aim_4c_allspace_field_result *result_out)
{
    if (!ctx || !density || !cps || !report || !result_out) return AIM_ERR_ARG;
    aim_4c_allspace_state state = {0};
    aim_4c_allspace_field_result result = {0};
    aim_4c_mirror_frame frame = {0};
    int32_t rc = aim_4c_allspace_state_init(&state, density, 2);
    if (rc == AIM_OK) rc = aim_4c_mirror_frame_init(ctx, &state, &frame, &result);
    if (rc == AIM_OK) rc = aim_4c_mirror_geometry(&state, &frame, cps, report, &result);
    if (rc == AIM_OK) rc = aim_4c_mirror_integrate(&state, &frame, &result);
    aim_4c_allspace_state_free(&state);
    if (rc == AIM_OK) *result_out = result;
    return rc;
}
