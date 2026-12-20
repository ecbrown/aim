/*
 * test_4c_allspace_reference.c — One-center, all-space 4c field-energy reference
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_4c_internal.h"
#include "aim_test_4c_he_2e_fixture.h"
#include "aim_test_spinor.h"

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef AIM_BINARY_DIR
#define AIM_BINARY_DIR "."
#endif

enum {
    REF_N = 0,
    REF_T,
    REF_VNE_ENDPOINT,
    REF_VNE_FIELD,
    REF_C_ENDPOINT,
    REF_C_VOLUME,
    REF_G_ENDPOINT,
    REF_G_VOLUME,
    REF_R_ENDPOINT,
    REF_R_VOLUME,
    REF_B_ENDPOINT,
    REF_B_VOLUME,
    REF_COUNT
};

static int g_fail;

#define CHECK(cond, ...)                                                        \
    do {                                                                        \
        if (!(cond)) {                                                          \
            fprintf(stderr, "FAIL %s:%d: ", __FILE__, __LINE__);               \
            fprintf(stderr, __VA_ARGS__);                                       \
            fputc('\n', stderr);                                                \
            g_fail = 1;                                                         \
        }                                                                       \
    } while (0)

typedef struct allspace_state {
    const aim_wfx_4c_density *density;
    aim_density_source source;
    aim_4c_bie_engine engine;
    aim_4c_pair_transition_basis basis;
    aim_4c_pair_transition_fields fields;
    aim_kinetic_eval_fn kinetic_eval;
    double *source_scratch;
    double *kinetic_scratch;
} allspace_state;

static void kahan_add(double x, double *sum, double *correction)
{
    const double y = x - *correction;
    const double t = *sum + y;
    *correction = (t - *sum) - y;
    *sum = t;
}

static int close_scaled(double got, double want, double abs_tol, double rel_tol)
{
    return isfinite(got) && isfinite(want) && fabs(got - want) <= abs_tol + rel_tol * fmax(fabs(got), fabs(want));
}

static int onebody_transition_expectation(const allspace_state *state,
                                          const aim_4c_pair_complex *matrix,
                                          double *value_out)
{
    if (!state || !state->density || !state->engine.d_dense_re || !state->engine.d_dense_im || !matrix || !value_out)
        return AIM_ERR_ARG;
    const size_t n = (size_t)state->density->n_active_spinors;
    if (n == 0u || n > SIZE_MAX / n) return AIM_ERR_RANGE;
    double re = 0.0, re_c = 0.0, im = 0.0, im_c = 0.0;
    for (size_t pq = 0; pq < n * n; ++pq) {
        const double dr = state->engine.d_dense_re[pq];
        const double di = state->engine.d_dense_im[pq];
        const double mr = matrix[pq].re;
        const double mi = matrix[pq].im;
        if (!isfinite(dr) || !isfinite(di) || !isfinite(mr) || !isfinite(mi)) return AIM_ERR_RANGE;
        kahan_add(dr * mr - di * mi, &re, &re_c);
        kahan_add(dr * mi + di * mr, &im, &im_c);
    }
    if (!isfinite(re) || !isfinite(im)) return AIM_ERR_RANGE;
    if (fabs(im) > 512.0 * DBL_EPSILON * fmax(1.0, fabs(re))) return AIM_ERR_PARSE;
    *value_out = re;
    return AIM_OK;
}

static int32_t allspace_state_init(allspace_state *state, const aim_wfx_4c_density *density)
{
    if (!state || !density) return AIM_ERR_ARG;
    memset(state, 0, sizeof(*state));
    if (density->n_atoms != 1 || density->real_n_atoms != 1 || !density->atomic_Z || !density->atom_xyz ||
        !density->center_role || density->center_role[0] != AIM_CENTER_NUCLEUS ||
        !isfinite(density->atomic_Z[0]) || density->atomic_Z[0] <= 0.0 ||
        (density->nuclear_zeta && (!isfinite(density->nuclear_zeta[0]) || density->nuclear_zeta[0] < 0.0)))
        return AIM_ERR_UNSUPPORTED;
    if (density->has_active_2rdm) return AIM_ERR_UNSUPPORTED;
    if (density->pair_unavailable || density->xc_tier == AIM_XC_UNAVAILABLE) return AIM_ERR_UNSUPPORTED;
    state->density = density;
    int32_t rc = aim_wfx_4c_density_as_source(density, &state->source);
    if (rc != AIM_OK) return rc;
    if (state->source.n_scratch < 0 || (uint64_t)state->source.n_scratch > SIZE_MAX / sizeof(double))
        return AIM_ERR_RANGE;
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
    rc = aim_4c_pair_transition_fields_init(density->n_active_spinors, &state->fields);
    return rc;
}

static void allspace_state_free(allspace_state *state)
{
    if (!state) return;
    aim_4c_pair_transition_fields_free(&state->fields);
    aim_4c_pair_transition_basis_free(&state->basis);
    aim_4c_bie_engine_free(&state->engine);
    free(state->source_scratch);
    free(state->kinetic_scratch);
    memset(state, 0, sizeof(*state));
}

static int32_t allspace_point_eval(allspace_state *state, const double xyz[3], double values[REF_COUNT])
{
    if (!state || !xyz || !values) return AIM_ERR_ARG;
    const aim_wfx_4c_density *d = state->density;
    double rho = NAN, kinetic = NAN, kinetic_unused = NAN;
    int32_t rc = state->source.eval(state->source.user, xyz, 0, state->source_scratch, &rho, NULL, NULL);
    if (rc != AIM_OK) return rc;
    rc = state->kinetic_eval((void *)d, xyz, state->kinetic_scratch, &kinetic, &kinetic_unused);
    if (rc != AIM_OK) return rc;
    rc = aim_4c_pair_transition_fields_at(d, &state->basis, xyz, &state->fields);
    if (rc != AIM_OK) return rc;
    aim_4c_pair_field_result pair;
    rc = aim_4c_pair_transition_field_contract(&state->engine, &state->fields, &pair);
    if (rc != AIM_OK) return rc;

    const size_t n = (size_t)d->n_active_spinors;
    if (n > SIZE_MAX / n) return AIM_ERR_RANGE;
    const size_t n2 = n * n;
    const aim_4c_pair_complex *charge = state->fields.values +
        (size_t)AIM_4C_PAIR_TRANSITION_CHARGE_SOURCE * n2;
    const aim_4c_pair_complex *electric[3];
    for (int32_t axis = 0; axis < 3; ++axis) {
        electric[axis] = state->fields.values +
            ((size_t)AIM_4C_PAIR_TRANSITION_ELECTRIC_X + (size_t)axis) * n2;
    }
    double electron_charge = NAN, electron_field[3] = {NAN, NAN, NAN};
    rc = onebody_transition_expectation(state, charge, &electron_charge);
    if (rc != AIM_OK) return rc;
    for (int32_t axis = 0; axis < 3; ++axis) {
        rc = onebody_transition_expectation(state, electric[axis], &electron_field[axis]);
        if (rc != AIM_OK) return rc;
    }
    if (!isfinite(rho) || !isfinite(kinetic) || !close_scaled(-electron_charge, rho, 2e-12, 2e-11))
        return AIM_ERR_PARSE;

    const double dx = xyz[0] - d->atom_xyz[0];
    const double dy = xyz[1] - d->atom_xyz[1];
    const double dz = xyz[2] - d->atom_xyz[2];
    const double r2 = dx * dx + dy * dy + dz * dz;
    const double r = sqrt(r2);
    if (!(r > 0.0) || !isfinite(r)) return AIM_ERR_RANGE;
    const double z = d->atomic_Z[0];
    const double zeta = d->nuclear_zeta ? d->nuclear_zeta[0] : 0.0;
    const double nuclear_phi = zeta > 0.0 ? aim_nuclear_gaussian_potential(z, zeta, r) : z / r;
    const double field_factor = zeta > 0.0 ? aim_nuclear_gaussian_field_factor(z, zeta, r) : z / (r2 * r);
    double cross = 0.0;
    cross += dx * field_factor * electron_field[0];
    cross += dy * field_factor * electron_field[1];
    cross += dz * field_factor * electron_field[2];
    if (!isfinite(nuclear_phi) || !isfinite(cross)) return AIM_ERR_RANGE;

    values[REF_N] = rho;
    values[REF_T] = kinetic; /* Signed, rest-subtracted Dirac kinetic density; never clipped. */
    values[REF_VNE_ENDPOINT] = -rho * nuclear_phi;
    values[REF_VNE_FIELD] = cross / (4.0 * AIM_PI);
    values[REF_C_ENDPOINT] = pair.coulomb.endpoint;
    values[REF_C_VOLUME] = pair.coulomb.volume;
    values[REF_G_ENDPOINT] = pair.gaunt.endpoint;
    values[REF_G_VOLUME] = pair.gaunt.volume;
    values[REF_R_ENDPOINT] = pair.retardation.endpoint;
    values[REF_R_VOLUME] = pair.retardation.volume;
    values[REF_B_ENDPOINT] = pair.breit.endpoint;
    values[REF_B_VOLUME] = pair.breit.volume;
    for (int32_t k = 0; k < REF_COUNT; ++k) if (!isfinite(values[k])) return AIM_ERR_RANGE;
    return AIM_OK;
}

static int32_t integrate_panel(allspace_state *state, int32_t order, double lo, double hi,
                               int32_t compactified, const double *directions, const double *angular_weights,
                               int32_t n_ang, double integral[REF_COUNT])
{
    double *nodes = NULL, *weights = NULL;
    int32_t rc = aim_quad_sample_gauss_n(order, &nodes, &weights);
    if (rc != AIM_OK) return rc;
    double sums[REF_COUNT] = {0.0}, corrections[REF_COUNT] = {0.0};
    const double tail_scale = 1.0;
    for (int32_t i = 0; i < order; ++i) {
        const double t = 0.5 * (nodes[i] + 1.0);
        const double wt = 0.5 * weights[i];
        double r = 0.0, dr = 0.0;
        if (compactified) {
            const double rem = 1.0 - t;
            r = lo + tail_scale * t / rem;
            dr = tail_scale / (rem * rem);
        } else {
            r = lo + (hi - lo) * t;
            dr = hi - lo;
        }
        const double radial_weight = r * r * wt * dr;
        const double radial_direction[3] = {1.0, 0.0, 0.0};
        const int32_t count = n_ang > 0 ? n_ang : 1;
        for (int32_t a = 0; a < count; ++a) {
            const double *u = n_ang > 0 ? directions + 3u * (size_t)a : radial_direction;
            const double weight = radial_weight * (n_ang > 0 ? angular_weights[a] : 4.0 * AIM_PI);
            const double xyz[3] = {state->density->atom_xyz[0] + r * u[0],
                                   state->density->atom_xyz[1] + r * u[1],
                                   state->density->atom_xyz[2] + r * u[2]};
            double point[REF_COUNT];
            rc = allspace_point_eval(state, xyz, point);
            if (rc != AIM_OK) break;
            for (int32_t k = 0; k < REF_COUNT; ++k) kahan_add(weight * point[k], &sums[k], &corrections[k]);
        }
        if (rc != AIM_OK) break;
    }
    free(nodes);
    free(weights);
    if (rc != AIM_OK) return rc;
    for (int32_t k = 0; k < REF_COUNT; ++k) integral[k] = sums[k];
    return AIM_OK;
}

static int32_t integrate_allspace_order(allspace_state *state, int32_t order, int32_t angular_order,
                                        double integral[REF_COUNT], int32_t *angular_points_out)
{
    const aim_wfx_4c_density *d = state->density;
    const double zeta = d->nuclear_zeta ? d->nuclear_zeta[0] : 0.0;
    const double core = zeta > 0.0 ? fmin(0.02, 8.0 / sqrt(zeta)) : 0.02;
    const double edges[] = {0.0, core, 0.1, 0.5, 2.0, 8.0, 24.0};
    double sums[REF_COUNT] = {0.0}, corrections[REF_COUNT] = {0.0};
    double *directions = NULL, *angular_weights = NULL;
    int32_t n_ang = 0, rc = AIM_OK;
    if (angular_order > 0) {
        rc = aim_lebedev_sphere(angular_order, 1, &directions, &angular_weights, &n_ang);
        if (rc != AIM_OK) return rc;
    }
    for (size_t panel = 0; panel + 1u < sizeof(edges) / sizeof(edges[0]); ++panel) {
        double part[REF_COUNT];
        rc = integrate_panel(state, order, edges[panel], edges[panel + 1u], 0,
                             directions, angular_weights, n_ang, part);
        if (rc != AIM_OK) goto done;
        for (int32_t k = 0; k < REF_COUNT; ++k) kahan_add(part[k], &sums[k], &corrections[k]);
    }
    double tail[REF_COUNT];
    rc = integrate_panel(state, order, edges[sizeof(edges) / sizeof(edges[0]) - 1u], 0.0, 1,
                         directions, angular_weights, n_ang, tail);
    if (rc != AIM_OK) goto done;
    for (int32_t k = 0; k < REF_COUNT; ++k) integral[k] = sums[k] + tail[k];
    *angular_points_out = n_ang > 0 ? n_ang : 1;
done:
    free(directions);
    free(angular_weights);
    return rc;
}

static int32_t integrate_allspace_adaptive(allspace_state *state, double integral[REF_COUNT],
                                           double error[REF_COUNT], int32_t spherical,
                                           int32_t *order_out, int32_t *angular_points_out)
{
    static const int32_t orders[] = {12, 24, 48, 96};
    static const int32_t angular_orders[] = {14, 26, 50, 86};
    double previous[REF_COUNT] = {0.0};
    int have_previous = 0;
    for (size_t level = 0; level < sizeof(orders) / sizeof(orders[0]); ++level) {
        double current[REF_COUNT];
        int32_t angular_points = 0;
        int32_t rc = integrate_allspace_order(state, orders[level], spherical ? 0 : angular_orders[level],
                                              current, &angular_points);
        if (rc != AIM_OK) return rc;
        if (have_previous) {
            int converged = 1;
            for (int32_t k = 0; k < REF_COUNT; ++k) {
                error[k] = fabs(current[k] - previous[k]);
                if (error[k] > 2e-9 + 2e-9 * fabs(current[k])) converged = 0;
            }
            if (converged) {
                memcpy(integral, current, sizeof(current));
                *order_out = orders[level];
                *angular_points_out = angular_points;
                return AIM_OK;
            }
        }
        memcpy(previous, current, sizeof(current));
        have_previous = 1;
    }
    return AIM_ERR_CONVERGE;
}

static int inspect_angular_state(allspace_state *state, int32_t *spherical_out)
{
    static const double radii[] = {0.03, 0.2, 1.0, 4.0};
    double *directions = NULL, *weights = NULL;
    int32_t n_ang = 0;
    int32_t rc = aim_lebedev_sphere(86, 1, &directions, &weights, &n_ang);
    CHECK(rc == AIM_OK && n_ang == 86, "construct positive Lebedev-86 angular control (%d, %d)", rc, (int)n_ang);
    if (rc != AIM_OK) { free(directions); free(weights); return 0; }
    int ok = 1;
    int32_t spherical = 1;
    for (size_t ir = 0; ir < sizeof(radii) / sizeof(radii[0]); ++ir) {
        double reference[REF_COUNT];
        const double *u0 = directions;
        const double xyz0[3] = {state->density->atom_xyz[0] + radii[ir] * u0[0],
                                state->density->atom_xyz[1] + radii[ir] * u0[1],
                                state->density->atom_xyz[2] + radii[ir] * u0[2]};
        rc = allspace_point_eval(state, xyz0, reference);
        if (rc != AIM_OK) { ok = 0; break; }
        double angular_weight_sum = 0.0;
        for (int32_t a = 0; a < n_ang; ++a) {
            const double *u = directions + 3u * (size_t)a;
            const double xyz[3] = {state->density->atom_xyz[0] + radii[ir] * u[0],
                                   state->density->atom_xyz[1] + radii[ir] * u[1],
                                   state->density->atom_xyz[2] + radii[ir] * u[2]};
            double point[REF_COUNT];
            rc = allspace_point_eval(state, xyz, point);
            if (rc != AIM_OK) { ok = 0; break; }
            angular_weight_sum += weights[a];
            for (int32_t k = 0; k < REF_COUNT; ++k) {
                if (!close_scaled(point[k], reference[k], 2e-10, 2e-8)) spherical = 0;
            }
        }
        CHECK(ok && close_scaled(angular_weight_sum, 4.0 * AIM_PI, 2e-13, 2e-13),
              "radius %.6g samples finite J0, signed T, and pair fields on positive Lebedev-86", radii[ir]);
        if (!ok) break;
    }
    free(directions);
    free(weights);
    *spherical_out = spherical;
    printf("All-space angular control: %s\n", spherical ? "sampled scalar observables radial" : "angular integration required");
    return ok;
}

static int verify_single_basin(aim_ctx *ctx, const aim_wfx_4c_density *density)
{
    aim_density_source source;
    int32_t rc = aim_wfx_4c_density_as_source(density, &source);
    CHECK(rc == AIM_OK, "construct the J0 spatial density source (%d)", rc);
    if (rc != AIM_OK) return 0;
    const aim_cp_search_options options = {1e-14, 24.0, 6, 0};
    aim_cp cps[64];
    aim_cp_search_report report;
    rc = aim_search_critical_points_source(ctx, &source, &options, 64, cps, &report);
    const int one = rc == AIM_OK && report.n_written == 1 && report.n_found == 1 && report.euler == 1 &&
                    report.counts_nbrc[0] == 1 && report.counts_nbrc[1] == 0 &&
                    report.counts_nbrc[2] == 0 && report.counts_nbrc[3] == 0;
    CHECK(one, "stationary J0 has one isolated attractor and (n,b,r,c)=(1,0,0,0), rc=%d counts=%d,%d,%d,%d",
          rc, report.counts_nbrc[0], report.counts_nbrc[1], report.counts_nbrc[2], report.counts_nbrc[3]);
    return one;
}

static int compare_integrals(aim_ctx *ctx, const aim_wfx_4c_density *density, const char *label,
                             int check_native_manifest)
{
    allspace_state state;
    memset(&state, 0, sizeof(state));
    int32_t rc = allspace_state_init(&state, density);
    CHECK(rc == AIM_OK, "%s all-space pair/kinetic evaluator is supported (%d)", label, rc);
    if (rc != AIM_OK) { allspace_state_free(&state); return 0; }
    int32_t wfx_state = -1, source_root = -1, source_symmetry = -1;
    char density_kind[64] = {0};
    double electron_count = NAN, rdm_trace = NAN;
    rc = aim_wfx_4c_density_get_state(density, &wfx_state, density_kind, (int32_t)sizeof(density_kind),
                                      &source_root, &source_symmetry, &electron_count, &rdm_trace);
    CHECK(rc == AIM_OK && wfx_state > 0 && density_kind[0] != '\0' &&
          isfinite(electron_count) && isfinite(rdm_trace),
          "%s selected source identity and finite trace are reported (%d)", label, rc);
    if (rc != AIM_OK) { allspace_state_free(&state); return 0; }
    printf("%s selected_wfx_state=%d density_kind=%s electrons=%.12g rdm_trace=%.12g "
           "source_root=%d source_symmetry=%d\n",
           label, (int)wfx_state, density_kind, electron_count, rdm_trace, (int)source_root, (int)source_symmetry);
    int32_t spherical = 0;
    if (!verify_single_basin(ctx, density) || !inspect_angular_state(&state, &spherical)) {
        allspace_state_free(&state);
        return 0;
    }

    double values[REF_COUNT], errors[REF_COUNT];
    int32_t order = 0, angular_points = 0;
    rc = integrate_allspace_adaptive(&state, values, errors, spherical, &order, &angular_points);
    CHECK(rc == AIM_OK, "%s compactified radial quadrature converges (rc=%d)", label, rc);
    if (rc != AIM_OK) { allspace_state_free(&state); return 0; }

    double ref_n = NAN, ref_t = NAN, ref_vne = NAN, dipole[3] = {NAN, NAN, NAN};
    rc = aim_4c_mol_ref_1e(ctx, density, &ref_n, &ref_t, &ref_vne, dipole);
    CHECK(rc == AIM_OK, "%s independent one-electron whole-space reference (%d)", label, rc);
    double ref_dc = NAN, ref_dcg = NAN, ref_dcb = NAN;
    if (rc == AIM_OK) {
        CHECK(aim_4c_mol_ref_energy(ctx, density, AIM_4C_BIE_COULOMB, &ref_dc) == AIM_OK,
              "%s independent Dirac-Coulomb molecular reference", label);
        CHECK(aim_4c_mol_ref_energy(ctx, density, AIM_4C_BIE_GAUNT, &ref_dcg) == AIM_OK,
              "%s independent Dirac-Coulomb-Gaunt molecular reference", label);
        CHECK(aim_4c_mol_ref_energy(ctx, density, AIM_4C_BIE_BREIT, &ref_dcb) == AIM_OK,
              "%s independent full-Breit molecular reference", label);
    }
    const double ref_ee_c = ref_dc - ref_t - ref_vne;
    const double ref_ee_g = ref_dcg - ref_dc;
    const double ref_ee_r = ref_dcb - ref_dcg;
    const double ref_ee_b = ref_dcb - ref_dc;
    const double targets[REF_COUNT] = {ref_n, ref_t, ref_vne, ref_vne,
                                       ref_ee_c, ref_ee_c, ref_ee_g, ref_ee_g,
                                       ref_ee_r, ref_ee_r, ref_ee_b, ref_ee_b};
    const char *const names[REF_COUNT] = {"N", "signed_T", "Vne_endpoint", "Vne_field",
                                          "C_endpoint", "C_volume", "G_endpoint", "G_volume",
                                          "R_endpoint", "R_volume", "Breit_endpoint", "Breit_volume"};
    for (int32_t k = 0; k < REF_COUNT; ++k) {
        const double tolerance = 5e-8 + 8.0 * errors[k];
        CHECK(close_scaled(values[k], targets[k], tolerance, 0.0),
              "%s %s %.16g vs independent whole-molecule %.16g (quadrature delta %.3e)",
              label, names[k], values[k], targets[k], errors[k]);
    }
    const double field_pair = values[REF_C_VOLUME] + values[REF_B_VOLUME];
    const double full_field_energy = values[REF_T] + values[REF_VNE_FIELD] + field_pair;
    const double full_error = errors[REF_T] + errors[REF_VNE_FIELD] + errors[REF_C_VOLUME] + errors[REF_B_VOLUME];
    CHECK(close_scaled(full_field_energy, ref_dcb, 5e-8 + 8.0 * full_error, 0.0),
          "%s signed T plus all-space Coulomb/direct Breit field volumes closes to independent full-Breit molecular energy",
          label);
    CHECK(close_scaled(values[REF_B_VOLUME], values[REF_G_VOLUME] + values[REF_R_VOLUME], 2e-11, 2e-10),
          "%s direct Breit volume reconciles with its separately accumulated pair channels", label);

    if (check_native_manifest) {
        double native_operator_reference[4] = {NAN, NAN, NAN, NAN};
        CHECK(aim_4c_mol_ref_native_terms(ctx, density, native_operator_reference) == AIM_OK,
              "%s verifies the selected state-bound complete native operator record", label);
        CHECK(density->native_op_has_classes && density->native_op_classes[0] == 1 &&
              density->native_op_classes[1] == 1 && density->native_op_classes[2] == 1 &&
              density->native_op_classes[3] == 1 && strcmp(density->native_ss_model, "NONE") == 0,
              "%s host manifest declares the fully retained DCB pair operator", label);
        double native_one = NAN, native_two = NAN, native_total = NAN;
        int have_one = 0, have_two = 0, have_total = 0;
        for (int32_t i = 0; i < density->n_native_terms; ++i) {
            const char *name = density->native_term_names + (size_t)i * density->native_term_stride;
            if (strcmp(name, "one_electron") == 0) { native_one = density->native_term_values[i]; have_one = 1; }
            else if (strcmp(name, "two_electron") == 0) { native_two = density->native_term_values[i]; have_two = 1; }
            else if (strcmp(name, "total") == 0) { native_total = density->native_term_values[i]; have_total = 1; }
            else if (strcmp(name, "nuclear_repulsion") == 0 && density->native_term_values[i] != 0.0) {
                CHECK(0, "%s one-center host has no nuclear-repulsion contribution", label);
            } else if (strcmp(name, "small_small_model") == 0 && density->native_term_values[i] != 0.0) {
                CHECK(0, "%s host has no separate small-small model contribution", label);
            } else if (strcmp(name, "total") != 0 && strcmp(name, "one_electron") != 0 &&
                       strcmp(name, "two_electron") != 0 && strcmp(name, "nuclear_repulsion") != 0 &&
                       strcmp(name, "small_small_model") != 0 && density->native_term_values[i] != 0.0) {
                CHECK(0, "%s host contains an unevaluated nonzero term %s", label, name);
            }
        }
        CHECK(have_one && have_two && have_total, "%s native manifest has one_electron, two_electron and total", label);
        if (have_one && have_two && have_total) {
            CHECK(close_scaled(values[REF_T] + values[REF_VNE_FIELD], native_one, 8e-8, 0.0),
                  "%s integrated one-electron channel vs host aggregate term", label);
            CHECK(close_scaled(field_pair, native_two, 8e-8, 0.0) &&
                      close_scaled(field_pair, native_operator_reference[2], 8e-8, 0.0),
                  "%s integrated full pair-field aggregate vs host two-electron term", label);
            CHECK(close_scaled(full_field_energy, native_total, 1e-7, 0.0),
                  "%s integrated field energy vs host native total", label);
            printf("%s native aggregate one_electron=%.15g two_electron=%.15g total=%.15g; "
                   "field residual=%.3e (no host Gaunt/retardation split inferred)\n",
                   label, native_one, native_two, native_total, full_field_energy - native_total);
        }
    }
    printf("%s field integrals N=%.15g T_Dirac_signed=%.15g Vne=%.15g Coulomb=%.15g Gaunt=%.15g "
           "retardation=%.15g Breit=%.15g E_field=%.15g E_reference=%.15g delta=%+.3e\n",
           label, values[REF_N], values[REF_T], values[REF_VNE_FIELD], values[REF_C_VOLUME],
           values[REF_G_VOLUME], values[REF_R_VOLUME], values[REF_B_VOLUME], full_field_energy, ref_dcb,
           full_field_energy - ref_dcb);
    printf("%s selector=stationary_3D_J0; M1=open; kinetic=signed_rest_subtracted_Dirac; "
           "active_2rdm_cumulant=%s; regional_kinetic_K2=open; "
           "joint_quantum_nuclear=not_applicable; worldtube=not_applicable\n",
           label, density->has_active_2rdm ? "present" : "absent_determinant_pair_only");
    printf("%s compactified radial order=%d angular points=%d dN=%.3e dT=%.3e dVne=(%.3e,%.3e) "
           "dC=(%.3e,%.3e) dG=(%.3e,%.3e) dR=(%.3e,%.3e) dBreit=(%.3e,%.3e)\n",
           label, (int)order, (int)angular_points, errors[REF_N], errors[REF_T], errors[REF_VNE_ENDPOINT], errors[REF_VNE_FIELD],
           errors[REF_C_ENDPOINT], errors[REF_C_VOLUME], errors[REF_G_ENDPOINT], errors[REF_G_VOLUME],
           errors[REF_R_ENDPOINT], errors[REF_R_VOLUME], errors[REF_B_ENDPOINT], errors[REF_B_VOLUME]);
    allspace_state_free(&state);
    return !g_fail;
}

static aim_wfx_4c_density *load_synthetic_state(const char *path, int two_electron)
{
    int32_t status = AIM_OK;
    aim_wfx_4c_density *density = two_electron
        ? aim_wfx_4c_density_load_state(path, 1, "DHF", &status)
        : aim_wfx_4c_density_load_state(path, 1, "CI_UNRELAXED", &status);
    CHECK(density && status == AIM_OK, "%s synthetic WFX state loads (%d)", two_electron ? "two-electron" : "one-electron", status);
    if (density) {
        CHECK(!density->has_active_2rdm && !density->pair_unavailable,
              "%s fixture is a supported determinant-only pair state", two_electron ? "two-electron" : "one-electron");
    }
    return density;
}

int main(void)
{
    char path[1024];
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    CHECK(ctx != NULL, "create a serial context");
    if (!ctx) return 1;

    (void)snprintf(path, sizeof(path), "%s/test_4c_allspace_one.wfx", AIM_BINARY_DIR);
    CHECK(aim_test_write_hydrogenic_spinor(path, 0.73, 1, 0.0), "write the existing one-electron spinor generator fixture");
    aim_wfx_4c_density *one = load_synthetic_state(path, 0);
    if (one) {
        (void)compare_integrals(ctx, one, "synthetic_1e_point_nucleus", 0);
        aim_wfx_4c_density_destroy(one);
    }
    (void)remove(path);

    char wfx[4096];
    const int fixture_ok = aim_test_4c_he_2e_breit_wfx(wfx, sizeof(wfx));
    CHECK(fixture_ok, "format shared two-electron DCB fixture");
    if (fixture_ok) {
        (void)snprintf(path, sizeof(path), "%s/test_4c_allspace_two.wfx", AIM_BINARY_DIR);
        FILE *fp = fopen(path, "wb");
        CHECK(fp != NULL, "open two-electron fixture file");
        if (fp) {
            const size_t n = strlen(wfx);
            const size_t written = fwrite(wfx, 1u, n, fp);
            const int close_status = fclose(fp);
            CHECK(written == n && close_status == 0, "write two-electron fixture file");
            if (written == n && close_status == 0) {
                aim_wfx_4c_density *two = load_synthetic_state(path, 1);
                if (two) {
                    (void)compare_integrals(ctx, two, "synthetic_2e_point_nucleus", 0);
                    aim_wfx_4c_density_destroy(two);
                }
            }
        }
        (void)remove(path);
    }

    const char *host_path = getenv("AIM_TEST_4C_HE_WFX");
    if (host_path && host_path[0]) {
        int32_t status = AIM_OK;
        aim_wfx_4c_density *host = aim_wfx_4c_density_load_project_state(host_path, &status);
        CHECK(host && status == AIM_OK, "optional immutable ChronusQ He WFX loads through project-state selection (%d)", status);
        if (host) {
            CHECK(strcmp(host->hamiltonian, "4C-DCB") == 0, "optional ChronusQ He declares 4C-DCB");
            (void)compare_integrals(ctx, host, "optional_chronusq_he_dcb", 1);
            aim_wfx_4c_density_destroy(host);
        }
    } else {
        puts("optional ChronusQ He diagnostic not requested; no external fixture is required by this test");
    }
    aim_ctx_destroy(ctx);
    if (g_fail) return 1;
    puts("4c all-space field and independent molecular references passed");
    return 0;
}
