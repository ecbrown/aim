/*
 * Native helium, helium-ion and H2+ Dirac-Coulomb controls through the public API.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#define CHECK(condition) do { \
    if (!(condition)) { \
        fprintf(stderr, "KR public, line %d: %s\n", __LINE__, #condition); \
        return 0; \
    } \
} while (0)

/* Independent one-shell point-He STO-3G pencil in the normalized basis
 * G chi, (sigma.p) G chi. The scalar radial squares before normalization
 * are sums of (u + v r^2) exp(-p r^2). The lower block includes -2c^2. */
static void helium_reference(double c, double *one, double *direct)
{
    const double alpha[3] = {6.362421394, 1.158922999, 0.3136497915};
    const double coeff[3] = {0.1543289673, 0.5353281423, 0.4446345422};
    const double pi = acos(-1.0);
    double d[3], p[9], u[9], v[9];
    double n = 0.0, q = 0.0, vl = 0.0, vs = 0.0;
    for (int i = 0; i < 3; ++i)
        d[i] = coeff[i] * pow(2.0 * alpha[i] / pi, 0.75);
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            const int k = 3 * i + j;
            p[k] = alpha[i] + alpha[j];
            u[k] = d[i] * d[j];
            v[k] = 4.0 * alpha[i] * alpha[j] * u[k];
            const double integral = pow(pi / p[k], 1.5);
            n += u[k] * integral;
            q += 1.5 * v[k] * integral / p[k];
            vl -= 4.0 * pi * u[k] / p[k];
            vs -= 4.0 * pi * v[k] / (p[k] * p[k]);
        }
    const double large = vl / n;
    const double small = vs / q - 2.0 * c * c;
    const double cross = c * sqrt(q / n);
    const double gap = large - small;
    *one = large + 2.0 * cross * cross / (gap + hypot(gap, 2.0 * cross));
    const double t = cross / (*one - small);
    for (int i = 0; i < 9; ++i) {
        u[i] /= n * (1.0 + t * t);
        v[i] *= t * t / (q * (1.0 + t * t));
    }

    /* The two spinors are pointwise orthogonal since (sigma.r)^2 = r^2 I.
     * Only the direct integral survives. Each r^2 factor is the negative
     * exponent derivative of the same-centre Gaussian Coulomb integral. */
    *direct = 0.0;
    for (int i = 0; i < 9; ++i)
        for (int j = 0; j < 9; ++j) {
            const double s = p[i] + p[j];
            const double j00 = 2.0 * pow(pi, 2.5) / (p[i] * p[j] * sqrt(s));
            const double a = 1.0 / p[i] + 0.5 / s;
            const double b = 1.0 / p[j] + 0.5 / s;
            *direct += j00 * ((u[i] + a * v[i]) * (u[j] + b * v[j]) +
                              0.5 * v[i] * v[j] / (s * s));
        }
}

static int check_rdms(const aim_kr_gasscf_result *result, double one, double direct)
{
    const aim_rdm_archive *archive = aim_kr_gasscf_result_rdm_archive(result);
    aim_rdm_state state;
    aim_rdm_basis_map map;
    CHECK(archive && aim_rdm_archive_state_count(archive) == 1u);
    CHECK(aim_rdm_archive_state_info(archive, 0u, &state) == AIM_OK);
    CHECK(state.state_id == 37 && state.solved && state.converged && state.selected);
    CHECK(state.has_native_root && state.root_resolved && state.native_root == 0 && state.root_index_base == 0);
    CHECK(state.has_ensemble_weight && state.ensemble_weight == 3.0);
    CHECK(state.has_energy && fabs(state.energy - (2.0 * one + direct)) < 5e-8);
    CHECK(!state.has_multiplicity && !state.has_spin_projection);
    CHECK(aim_rdm_archive_basis_root_count(archive) == 1u && aim_rdm_archive_basis_map_count(archive) == 1u);
    CHECK(aim_rdm_archive_basis_map_info(archive, 0u, &map) == AIM_OK);
    CHECK(map.state_id == -1 && map.n_parent_functions == 2 && map.n_functions == 2);
    CHECK(aim_rdm_archive_record_count(archive) == 2u && aim_rdm_archive_coverage_count(archive) == 2u);
    double energy = 0.0;
    for (int32_t rank = 1; rank <= 2; ++rank) {
        aim_rdm_record r;
        CHECK(aim_rdm_archive_record_info(archive, (size_t)(rank - 1), &r) == AIM_OK);
        CHECK(r.rank == (uint64_t)rank && r.bra_state_id == 37 && r.ket_state_id == 37);
        CHECK(r.real_values && r.imag_values && r.has_trace && r.has_expected_trace && r.trace_verified);
        CHECK(fabs(r.trace_real - 2.0) < 1e-11 && fabs(r.trace_imag) < 1e-11);
        CHECK(r.expected_trace_real == 2.0 && r.expected_trace_imag == 0.0);
        CHECK(strcmp(r.index_convention, AIM_RDM_INDEX_CANONICAL_V1) == 0);
        CHECK(strcmp(r.metric_convention, AIM_RDM_METRIC_ORTHONORMAL_DELTA) == 0);
        for (size_t i = 0u; i < r.n_axes; ++i)
            CHECK(r.dimensions[i] == 2 && strcmp(r.basis_by_axis[i], map.basis_id) == 0);
        double re[16], im[16], expected[16] = {0};
        size_t count = 0u;
        CHECK(aim_kr_gasscf_result_copy_ensemble_rdm(result, rank, 0u, NULL, NULL, &count) == AIM_ERR_RANGE);
        CHECK(count == (rank == 1 ? 4u : 16u) && count == r.value_count);
        CHECK(aim_kr_gasscf_result_copy_ensemble_rdm(result, rank, count, re, im, &count) == AIM_OK);
        /* Gamma1[p,q] = delta_pq. Gamma2[p,r,q,s] is its antisymmetric square. */
        if (rank == 1) {
            expected[0] = expected[3] = 1.0;
        } else {
            expected[5] = expected[10] = 1.0;
            expected[6] = expected[9] = -1.0;
        }
        for (size_t i = 0u; i < count; ++i) {
            CHECK(fabs(r.real_values[i] - expected[i]) < 1e-11 && fabs(r.imag_values[i]) < 1e-11);
            CHECK(fabs(re[i] - expected[i]) < 1e-11 && fabs(im[i]) < 1e-11);
            energy += (rank == 1 ? one : 0.25 * direct) * expected[i] * re[i];
        }
    }
    CHECK(fabs(energy - state.energy) < 5e-8);
    return 1;
}

static int check_spinors(const aim_kr_gasscf_result *result, int32_t nprim)
{
    enum { MAX_PRIM = 32 };
    aim_kr_spinor_primitive primitives[MAX_PRIM];
    double z = -1.0, zeta, xyz[3], re[8 * MAX_PRIM], im[8 * MAX_PRIM], pr[2], pi[2];
    int32_t partner[2];
    CHECK(nprim > 0 && nprim <= MAX_PRIM);
    const size_t count = 8u * (size_t)nprim;
    CHECK(aim_kr_gasscf_result_copy_spinor_basis(result, 1u, &z, &zeta, xyz, MAX_PRIM, primitives,
                                                 count - 1u, re, im, 2u, partner, pr, pi) == AIM_ERR_RANGE);
    CHECK(z == -1.0);
    CHECK(aim_kr_gasscf_result_copy_spinor_basis(result, 1u, &z, &zeta, xyz, MAX_PRIM, primitives,
                                                 count, re, im, 2u, partner, pr, pi) == AIM_OK);
    CHECK(z == 2.0 && zeta == 0.0 && xyz[0] == 0.0 && xyz[1] == 0.0 && xyz[2] == 0.0);
    CHECK(partner[0] == 1 && partner[1] == 0);
    CHECK(fabs(hypot(pr[0], pi[0]) - 1.0) < 1e-11 && hypot(pr[0] + pr[1], pi[0] + pi[1]) < 1e-11);
    /* Theta psi_0 = phase_0 psi_1 on both large and small Pauli blocks. */
    double norm[2] = {0.0, 0.0};
    for (int32_t k = 0; k < nprim; ++k) {
        CHECK(primitives[k].exponent > 0.0 && isfinite(primitives[k].weight));
        for (int c = 0; c < 4; ++c) {
            const int src = 8 * k + 2 * (c ^ 1);
            const int dst = 8 * k + 2 * c + 1;
            const double sign = (c & 1) ? 1.0 : -1.0;
            CHECK(fabs(pr[0] * re[dst] - pi[0] * im[dst] - sign * re[src]) < 1e-9);
            CHECK(fabs(pr[0] * im[dst] + pi[0] * re[dst] + sign * im[src]) < 1e-9);
            norm[c / 2] += re[src] * re[src] + im[src] * im[src];
        }
    }
    CHECK(norm[0] > 0.0 && norm[1] > 0.0);
    CHECK(aim_kr_gasscf_result_copy_state_time_reverse_map(result, 1u, partner, pr, pi) == AIM_OK);
    CHECK(partner[0] == 0 && fabs(hypot(pr[0], pi[0]) - 1.0) < 1e-11);
    return 1;
}

static int check_result(const aim_kr_gasscf_result *result, const aim_kr_gasscf_report *output)
{
    aim_kr_gasscf_certificate cert;
    aim_kr_gasscf_root_certificate root;
    aim_kr_gasscf_report report;
    aim_gasscf_state_request request;
    aim_gasscf_ensemble_state_info info;
    double one, direct;
    helium_reference(AIM_C_AU, &one, &direct);
    const double total = 2.0 * one + direct;
    CHECK(aim_kr_gasscf_result_certificate(result, &cert) == AIM_OK);
    CHECK(cert.n_atoms == 1 && cert.n_ao == 1 && cert.overlap_rank == 1 && cert.fixed_projector_rank == 2);
    CHECK(cert.n_spinors == 2 && cert.n_kramers_pairs == 1 && cert.normalization_verified);
    CHECK(cert.c_light == AIM_C_AU && !cert.finite_nucleus_mode && cert.spectral_gap_lower_bound_ha > 0.0);
    CHECK(cert.n_geometry_operations == 48 && cert.n_spatial_operations == 48 && cert.n_double_group_elements == 96);
    CHECK(cert.symmetry_scope == AIM_KR_GASSCF_ATOMIC_FINITE_SUBGROUP && strcmp(cert.spatial_group, "Oh") == 0);
    CHECK(fabs(cert.positive_energy_min_ha - one) < 2e-8);
    CHECK(aim_kr_gasscf_result_report(result, &report) == AIM_OK);
    CHECK(output->ensemble.status == AIM_OK && output->ensemble.converged && output->ensemble.has_aggregate_energy);
    CHECK(output->ensemble.aggregate_energy_hartree == report.ensemble.aggregate_energy_hartree);
    CHECK(report.ensemble.status == AIM_OK && report.ensemble.converged && !report.ensemble.symmetry_restored);
    CHECK(report.ensemble.has_aggregate_energy && fabs(report.ensemble.aggregate_energy_hartree - total) < 5e-8);
    CHECK(report.operator_kind == AIM_KR_GASSCF_DC && report.n_determinants == 1 && report.ensemble.n_states == 1u);
    CHECK(report.n_geometry_operations == 48 && report.n_certified_spatial_operations == 48);
    CHECK(report.n_double_group_elements == 96 && report.symmetry_scope == cert.symmetry_scope);
    CHECK(strcmp(report.spatial_group, cert.spatial_group) == 0);
    CHECK(aim_kr_gasscf_result_state_count(result) == 1u);
    CHECK(aim_kr_gasscf_result_state_request(result, 0u, &request) == AIM_OK);
    CHECK(request.has_state_id && request.state_id == 37 && request.selected && request.raw_weight == 3.0);
    CHECK(request.ordinal_kind == AIM_GASSCF_ORDINAL_SECTOR_LOCAL && request.ordinal_index_base == 0 &&
          request.ordinal == 0);
    CHECK(aim_kr_gasscf_result_state_info(result, 0u, &info) == AIM_OK);
    CHECK(info.solved && info.converged && info.status == AIM_OK && info.state_id == 37 && info.selected);
    CHECK(info.raw_weight == 3.0 && info.normalized_weight == 1.0 && !info.has_multiplicity);
    CHECK(info.has_physical_energy && fabs(info.physical_energy_hartree - total) < 5e-8);
    CHECK(info.has_solver_root_value && fabs(info.solver_root_value_hartree - total) < 5e-8);
    CHECK(info.has_resolved_sector_ordinal && info.resolved_sector_ordinal == 0);
    CHECK(aim_kr_gasscf_result_root_certificate(result, 0u, &root) == AIM_OK);
    CHECK(root.has_resolved_sector_ordinal && root.resolved_sector_ordinal == 0);
    CHECK(!root.has_cutoff_gap && isnan(root.cutoff_gap_hartree));
    CHECK(fabs(root.eigenvalue_hartree - total) < 5e-8);
    CHECK(root.eigen_residual_norm_hartree >= 0.0 && root.eigen_residual_norm_hartree < 1e-11);
    CHECK(root.root_follow_overlap > 1.0 - 1e-11 && root.root_follow_overlap <= 1.0);
    CHECK(info.has_root_follow_overlap && info.root_follow_overlap == root.root_follow_overlap);
    CHECK(aim_kr_gasscf_result_root_certificate(result, 1u, &root) == AIM_ERR_RANGE);
    CHECK(check_spinors(result, cert.n_primitives));
    CHECK(check_rdms(result, one, direct));
    return 1;
}

/* He+ in the same radial shell has exactly two degenerate Kramers roots.
 * Neither individual projector is unique. Their sum is the identity in any
 * spinor gauge and the two-particle density vanishes for each member. */
static int check_doublet(const aim_kr_gasscf_result *result, int32_t operator_kind)
{
    aim_kr_gasscf_report report;
    double one, direct;
    helium_reference(AIM_C_AU, &one, &direct);
    CHECK(aim_kr_gasscf_result_report(result, &report) == AIM_OK);
    CHECK(report.operator_kind == operator_kind);
    CHECK(report.ensemble.converged && report.ensemble.n_states == 2u && report.n_determinants == 2);
    CHECK(report.ensemble.has_aggregate_energy && fabs(report.ensemble.aggregate_energy_hartree - one) < 2e-8);
    CHECK(report.symmetry_scope == AIM_KR_GASSCF_ATOMIC_FINITE_SUBGROUP && !report.ensemble.symmetry_restored);
    CHECK(report.n_geometry_operations == 48 && report.n_certified_spatial_operations == 48);
    CHECK(report.n_double_group_elements == 96 && aim_kr_gasscf_result_state_count(result) == 2u);
    int32_t partner[2];
    double pr[2], pi[2];
    CHECK(aim_kr_gasscf_result_copy_state_time_reverse_map(result, 2u, partner, pr, pi) == AIM_OK);
    CHECK(partner[0] == 1 && partner[1] == 0);
    CHECK(fabs(hypot(pr[0], pi[0]) - 1.0) < 1e-10 && hypot(pr[0] + pr[1], pi[0] + pi[1]) < 1e-10);
    const aim_rdm_archive *archive = aim_kr_gasscf_result_rdm_archive(result);
    CHECK(archive && aim_rdm_archive_state_count(archive) == 2u && aim_rdm_archive_record_count(archive) == 4u);
    double sum_re[4] = {0.0}, sum_im[4] = {0.0};
    for (size_t k = 0u; k < 2u; ++k) {
        aim_gasscf_ensemble_state_info info;
        aim_kr_gasscf_root_certificate cert;
        aim_rdm_state state;
        aim_rdm_record r, pair;
        CHECK(aim_kr_gasscf_result_state_info(result, k, &info) == AIM_OK);
        CHECK(info.solved && info.converged && info.state_id == (k == 0u ? 37 : 11) && info.selected == (k == 1u));
        CHECK(!info.has_multiplicity && info.raw_weight == 3.0 && info.normalized_weight == 0.5);
        CHECK(info.has_physical_energy && fabs(info.physical_energy_hartree - one) < 2e-8);
        CHECK(info.has_resolved_sector_ordinal && info.resolved_sector_ordinal == (int64_t)k);
        CHECK(aim_kr_gasscf_result_root_certificate(result, k, &cert) == AIM_OK);
        CHECK(cert.has_resolved_sector_ordinal && cert.resolved_sector_ordinal == (int64_t)k);
        CHECK(!cert.has_cutoff_gap && isnan(cert.cutoff_gap_hartree));
        CHECK(fabs(cert.eigenvalue_hartree - one) < 2e-8 && cert.eigen_residual_norm_hartree < 1e-10);
        CHECK(cert.root_follow_overlap >= 0.0 && cert.root_follow_overlap <= 1.0);
        CHECK(aim_rdm_archive_state_info(archive, k, &state) == AIM_OK && state.state_id == info.state_id);
        CHECK(state.selected == info.selected && state.converged && state.has_native_root && state.root_resolved);
        CHECK(state.native_root == (int64_t)k && state.root_index_base == 0);
        CHECK(aim_rdm_archive_record_info(archive, 2u * k, &r) == AIM_OK);
        CHECK(r.rank == 1u && r.value_count == 4u && r.bra_state_id == info.state_id && r.ket_state_id == info.state_id);
        CHECK(r.trace_verified && r.real_values && r.imag_values && r.expected_trace_real == 1.0);
        const double *a = r.real_values, *b = r.imag_values;
        CHECK(fabs(a[0] + a[3] - 1.0) < 1e-10 && hypot(b[0], b[3]) < 1e-10);
        CHECK(hypot(a[1] - a[2], b[1] + b[2]) < 1e-10);
        CHECK(fabs(a[0] * a[3] - a[1] * a[1] - b[1] * b[1]) < 1e-10);
        for (size_t i = 0u; i < 4u; ++i) {
            sum_re[i] += a[i];
            sum_im[i] += b[i];
        }
        CHECK(aim_rdm_archive_record_info(archive, 2u * k + 1u, &pair) == AIM_OK);
        CHECK(pair.rank == 2u && pair.value_count == 16u && pair.bra_state_id == info.state_id &&
              pair.ket_state_id == info.state_id && pair.trace_verified && pair.expected_trace_real == 0.0);
        CHECK(pair.real_values && pair.imag_values);
        for (size_t i = 0u; i < 16u; ++i) CHECK(hypot(pair.real_values[i], pair.imag_values[i]) < 1e-11);
    }
    size_t count = 0u;
    double re[16], im[16];
    CHECK(aim_kr_gasscf_result_copy_ensemble_rdm(result, 1, 16u, re, im, &count) == AIM_OK && count == 4u);
    for (size_t i = 0u; i < 4u; ++i) {
        const double expected = i == 0u || i == 3u ? 1.0 : 0.0;
        CHECK(hypot(sum_re[i] - expected, sum_im[i]) < 1e-10);
        CHECK(hypot(re[i] - 0.5 * expected, im[i]) < 1e-10);
    }
    CHECK(aim_kr_gasscf_result_copy_ensemble_rdm(result, 2, 16u, re, im, &count) == AIM_OK && count == 16u);
    for (size_t i = 0u; i < 16u; ++i) CHECK(hypot(re[i], im[i]) < 1e-11);

    /* Both the CI space and the single orbital block are exhausted. */
    const double dh[4] = {1.0, 0.0, 0.0, 1.0}, zero[16] = {0.0};
    double dre[4], dim[4], cre[4], cim[4];
    aim_kr_gasscf_response_report cp;
    CHECK(aim_kr_gasscf_result_operator_response(result, dh, zero, zero, zero, 1e-10, 0u, NULL, NULL,
                                                 0u, NULL, NULL, &cp) == AIM_ERR_RANGE);
    CHECK(cp.orbital_generator_count == 4u && cp.ci_coefficient_count == 4u);
    CHECK(aim_kr_gasscf_result_operator_response(result, dh, zero, zero, zero, 1e-10, 4u, dre, dim,
                                                 4u, cre, cim, &cp) == AIM_ERR_UNSUPPORTED);
    CHECK(cp.status == AIM_ERR_UNSUPPORTED && cp.n_orbital_coordinates == 0 && cp.n_ci_tangents == 0);
    return 1;
}

static int run_case(int32_t n_electrons, int32_t operator_kind)
{
    const double z[1] = {2.0};
    const double xyz[3] = {0.0, 0.0, 0.0};
    const int32_t pair_space[1] = {0};
    const int32_t n_states = n_electrons == 2 ? 1 : 2;
    const aim_kr_gasscf_spec spec = {
        .operator_kind = operator_kind, .n_electrons = n_electrons, .n_kramers_pairs = 1,
        .pair_space = pair_space, .n_gas = 1, .gas_norb = {1},
        .cum_min = {n_electrons}, .cum_max = {n_electrons},
        .basis_name = "sto-3g", .c_light = AIM_C_AU, .max_determinants = n_states
    };
    const aim_gasscf_state_request request[2] = {
        {.has_state_id = 1, .state_id = 37, .irrep_component = -1,
         .ordinal_kind = AIM_GASSCF_ORDINAL_SECTOR_LOCAL, .ordinal = 0,
         .ordinal_index_base = 0, .raw_weight = 3.0, .selected = n_states == 1},
        {.has_state_id = 1, .state_id = 11, .irrep_component = -1,
         .ordinal_kind = AIM_GASSCF_ORDINAL_SECTOR_LOCAL, .ordinal = 1,
         .ordinal_index_base = 0, .raw_weight = 3.0, .selected = 1}
    };
    aim_gasscf_ensemble_spec *states = NULL;
    const int32_t rc = aim_gasscf_ensemble_spec_create(NULL, (size_t)n_states, request, NULL, &states);
    if (rc != AIM_OK) {
        fprintf(stderr, "KR helium request failed, status %d\n", (int)rc);
        return 1;
    }
    aim_kr_gasscf_report report;
    aim_kr_gasscf_result *result = aim_kr_gasscf_from_geometry(NULL, 1, z, xyz, &spec, states, &report);
    aim_gasscf_ensemble_spec_destroy(states);
    if (!result) {
        fprintf(stderr, "KR helium solve failed for N=%d, status %d, %s\n",
                (int)n_electrons, (int)report.ensemble.status, report.detail);
        return 1;
    }
    const int ok = n_states == 1 ? check_result(result, &report) : check_doublet(result, operator_kind);
    aim_kr_gasscf_result_destroy(result);
    return ok ? 0 : 1;
}

/* Exercise catalog identity discovery through the complete public native
 * path. The one-electron He+ STO-3G span has one Kramers pair and an exact
 * finite O_h double-group certificate; its complete named bundle must recover
 * the independent one-electron RKB energy and a trace-one Kramers average. */
static int run_named_corepresentation(void)
{
    const double z[1] = {2.0}, xyz[3] = {0.0, 0.0, 0.0};
    const int32_t pair_space[1] = {0};
    const aim_kr_gasscf_spec spec = {
        .operator_kind = AIM_KR_GASSCF_DC,
        .n_electrons = 1,
        .n_kramers_pairs = 1,
        .pair_space = pair_space,
        .n_gas = 1,
        .gas_norb = {1},
        .cum_min = {1},
        .cum_max = {1},
        .basis_name = "sto-3g",
        .max_determinants = 2
    };
    aim_kr_gasscf_symmetry_catalog *catalog = NULL;
    const int32_t catalog_rc = aim_kr_gasscf_symmetry_catalog_create(NULL, 1, z, xyz, &spec, &catalog);
    if (catalog_rc != AIM_OK || !catalog) {
        fprintf(stderr, "KR named He+ public catalog creation failed: status %d; detail: %s\n",
                (int)catalog_rc, aim_last_error_detail());
        aim_kr_gasscf_symmetry_catalog_destroy(catalog);
        return 0;
    }
    CHECK(aim_kr_gasscf_symmetry_catalog_operation_count(catalog) == 96);
    const size_t catalog_count = aim_kr_gasscf_symmetry_catalog_corepresentation_count(catalog);
    CHECK(catalog_count > 0u);

    aim_kr_gasscf_result *result = NULL;
    aim_kr_gasscf_corepresentation_identity selected_identity;
    memset(&selected_identity, 0, sizeof(selected_identity));
    aim_kr_gasscf_report report;
    int32_t eligible = 0;
    for (size_t i = 0u; i < catalog_count && !result; ++i) {
        aim_kr_gasscf_corepresentation_identity identity;
        CHECK(aim_kr_gasscf_symmetry_catalog_corepresentation(catalog, i, &identity) == AIM_OK);
        if (identity.central_character != -1 || identity.time_reversal_square != -1 || identity.state_count != 2)
            continue;
        ++eligible;
        const aim_kr_gasscf_corepresentation_request request = {
            .has_bundle_id = 0,
            .bundle_id = -1,
            .double_group = identity.double_group,
            .symmetry_fingerprint = identity.symmetry_fingerprint,
            .corepresentation = identity.corepresentation,
            .real_irrep_dimension = identity.real_irrep_dimension,
            .schur_dimension = identity.schur_dimension,
            .central_character = identity.central_character,
            .time_reversal_square = identity.time_reversal_square,
            .state_count = identity.state_count,
            .multiplet_ordinal = 0,
            .raw_weight = 1.0
        };
        aim_gasscf_ensemble_spec *states = NULL;
        CHECK(aim_kr_gasscf_corepresentation_spec_create(1u, &request, &states) == AIM_OK && states);
        memset(&report, 0, sizeof(report));
        aim_kr_gasscf_result *candidate = aim_kr_gasscf_from_geometry(
            NULL, 1, z, xyz, &spec, states, &report);
        aim_gasscf_ensemble_spec_destroy(states);
        if (candidate) {
            result = candidate;
            selected_identity = identity;
        } else {
            fprintf(stderr, "KR public corep candidate: index=%zu group=%s fingerprint=%s token=%s "
                "real_dimension=%d Schur=%d central=%d T2=%d state_count=%d status=%d determinants=%d "
                "detail=\"%s\" ensemble_detail=\"%s\" last_error=\"%s\"\n",
                i, identity.double_group ? identity.double_group : "",
                identity.symmetry_fingerprint ? identity.symmetry_fingerprint : "",
                identity.corepresentation ? identity.corepresentation : "",
                (int)identity.real_irrep_dimension, (int)identity.schur_dimension,
                (int)identity.central_character, (int)identity.time_reversal_square,
                (int)identity.state_count, (int)report.ensemble.status, (int)report.n_determinants,
                report.detail, report.ensemble.detail, aim_last_error_detail());
            CHECK(report.ensemble.status == AIM_ERR_UNSUPPORTED);
        }
    }
    CHECK(eligible > 0 && result);

    /* A stale canonical fingerprint is a constructible request, but the
     * native solver must resolve it against the rebuilt exact double group. */
    char stale_fingerprint[128];
    CHECK(selected_identity.symmetry_fingerprint);
    const int fingerprint_length = snprintf(stale_fingerprint, sizeof(stale_fingerprint), "%s",
                                            selected_identity.symmetry_fingerprint);
    CHECK(fingerprint_length > 0 && (size_t)fingerprint_length < sizeof(stale_fingerprint));
    stale_fingerprint[0] = stale_fingerprint[0] == '0' ? '1' : '0';
    const aim_kr_gasscf_corepresentation_request stale_request = {
        .has_bundle_id = 0,
        .bundle_id = -1,
        .double_group = selected_identity.double_group,
        .symmetry_fingerprint = stale_fingerprint,
        .corepresentation = selected_identity.corepresentation,
        .real_irrep_dimension = selected_identity.real_irrep_dimension,
        .schur_dimension = selected_identity.schur_dimension,
        .central_character = selected_identity.central_character,
        .time_reversal_square = selected_identity.time_reversal_square,
        .state_count = selected_identity.state_count,
        .multiplet_ordinal = 0,
        .raw_weight = 1.0
    };
    aim_gasscf_ensemble_spec *stale_states = NULL;
    CHECK(aim_kr_gasscf_corepresentation_spec_create(1u, &stale_request, &stale_states) == AIM_OK && stale_states);
    aim_kr_gasscf_report stale_report;
    aim_kr_gasscf_result *stale_result = aim_kr_gasscf_from_geometry(
        NULL, 1, z, xyz, &spec, stale_states, &stale_report);
    aim_gasscf_ensemble_spec_destroy(stale_states);
    CHECK(stale_result == NULL && stale_report.ensemble.status == AIM_ERR_UNSUPPORTED);

    double one, direct;
    helium_reference(AIM_C_AU, &one, &direct);
    aim_kr_gasscf_report solved_report;
    aim_kr_gasscf_certificate certificate;
    CHECK(aim_kr_gasscf_result_report(result, &solved_report) == AIM_OK);
    CHECK(aim_kr_gasscf_result_certificate(result, &certificate) == AIM_OK);
    CHECK(solved_report.ensemble.converged && !solved_report.ensemble.symmetry_restored &&
          solved_report.ensemble.n_states == 2u && solved_report.n_determinants == 2);
    CHECK(certificate.n_spinors == 2 && certificate.n_kramers_pairs == 1 &&
          certificate.n_geometry_operations == 48 && certificate.n_spatial_operations == 48 &&
          certificate.n_double_group_elements == 96 && certificate.symmetry_scope == AIM_KR_GASSCF_ATOMIC_FINITE_SUBGROUP &&
          strcmp(certificate.spatial_group, "Oh") == 0);
    CHECK(fabs(solved_report.ensemble.aggregate_energy_hartree - one) < 2e-8);
    CHECK(aim_kr_gasscf_result_corepresentation_count(result) == 1u);
    aim_kr_gasscf_corepresentation_request resolved_request;
    CHECK(aim_kr_gasscf_result_corepresentation_request(result, 0u, &resolved_request) == AIM_OK);
    CHECK(strcmp(resolved_request.double_group, selected_identity.double_group) == 0 &&
          strcmp(resolved_request.symmetry_fingerprint, selected_identity.symmetry_fingerprint) == 0 &&
          strcmp(resolved_request.corepresentation, selected_identity.corepresentation) == 0 &&
          resolved_request.real_irrep_dimension == selected_identity.real_irrep_dimension &&
          resolved_request.schur_dimension == selected_identity.schur_dimension &&
          resolved_request.state_count == 2 && resolved_request.central_character == -1 &&
          resolved_request.time_reversal_square == -1);
    size_t first_state = SIZE_MAX, bundle_count = 0u;
    CHECK(aim_kr_gasscf_result_corepresentation_state_range(result, 0u, &first_state, &bundle_count) == AIM_OK &&
          first_state == 0u && bundle_count == 2u);
    int32_t partner[2];
    double phase_re[2], phase_im[2];
    CHECK(aim_kr_gasscf_result_copy_state_time_reverse_map(result, 2u, partner, phase_re, phase_im) == AIM_OK &&
          partner[0] == 1 && partner[1] == 0 &&
          fabs(hypot(phase_re[0], phase_im[0]) - 1.0) < 1e-10 &&
          hypot(phase_re[0] + phase_re[1], phase_im[0] + phase_im[1]) < 1e-10);
    for (size_t state = 0u; state < 2u; ++state) {
        aim_kr_gasscf_root_certificate root;
        aim_gasscf_ensemble_state_info info;
        CHECK(aim_kr_gasscf_result_state_corepresentation_index(result, state) == 0);
        CHECK(aim_kr_gasscf_result_state_info(result, state, &info) == AIM_OK && info.converged &&
              info.normalized_weight == 0.5 && info.has_physical_energy &&
              fabs(info.physical_energy_hartree - one) < 2e-8 && strstr(info.detail, "corepresentation"));
        CHECK(aim_kr_gasscf_result_root_certificate(result, state, &root) == AIM_OK &&
              root.has_resolved_sector_ordinal && root.resolved_sector_ordinal == (int64_t)state &&
              !root.has_cutoff_gap && fabs(root.eigenvalue_hartree - one) < 2e-8 &&
              root.eigen_residual_norm_hartree < 1e-10);
    }
    double density_re[4], density_im[4];
    size_t density_count = 0u;
    CHECK(aim_kr_gasscf_result_copy_ensemble_rdm(result, 1, 4u, density_re, density_im,
                                                  &density_count) == AIM_OK && density_count == 4u);
    CHECK(fabs(density_re[0] - 0.5) < 1e-10 && fabs(density_re[3] - 0.5) < 1e-10 &&
          hypot(density_re[1], density_im[1]) < 1e-10 &&
          hypot(density_re[2], density_im[2]) < 1e-10 &&
          fabs(density_im[0]) < 1e-10 && fabs(density_im[3]) < 1e-10);
    double pair_re[16], pair_im[16];
    CHECK(aim_kr_gasscf_result_copy_ensemble_rdm(result, 2, 16u, pair_re, pair_im,
                                                  &density_count) == AIM_OK && density_count == 16u);
    for (size_t i = 0u; i < density_count; ++i) CHECK(hypot(pair_re[i], pair_im[i]) < 1e-11);
    /* Success here includes the public solver's exact generated-character,
     * group-action, antiunitary and eigen-residual certificates. */
    aim_kr_gasscf_result_destroy(stale_result);
    aim_kr_gasscf_result_destroy(result);
    aim_kr_gasscf_symmetry_catalog_destroy(catalog);
    return 1;
}

/* Point H2+ in the even and odd STO-3G combinations. The collinear s
 * orbitals have no spin-orbit matrix elements. For each parity the normalized
 * RKB pencil is specified by N=<G|G>, Q=<pG|pG>, V and pVp. With u=r-P,
 * the Coulomb moments of 1, u_z, u^2 have factors F0, -X F1, and
 * F0/p + X^2 F1 respectively, where X=P-C and p is the exponent sum. */
static double h2plus_reference(double separation, int parity)
{
    const double alpha[3] = {3.425250914, 0.6239137298, 0.168855404};
    const double coeff[3] = {0.1543289673, 0.5353281423, 0.4446345422};
    const double pi = acos(-1.0);
    double n = 0.0, q = 0.0, vl = 0.0, vs = 0.0;
    /* A = 0. Reflection symmetry gives AA plus parity times AB. */
    for (int site = 0; site < 2; ++site) {
        const double b = site * separation;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) {
                const double p = alpha[i] + alpha[j], mu = alpha[i] * alpha[j] / p;
                const double center = b * alpha[j] / p;
                const double scale = (site ? parity : 1) * coeff[i] * coeff[j] *
                    pow(4.0 * alpha[i] * alpha[j] / (pi * pi), 0.75) * exp(-mu * b * b);
                const double s = scale * pow(pi / p, 1.5);
                n += s;
                q += 2.0 * mu * (3.0 - 2.0 * mu * b * b) * s;
                for (int atom = 0; atom < 2; ++atom) {
                    const double x = center - atom * separation;
                    const double t = p * x * x;
                    const double f0 = t == 0.0 ? 1.0 : 0.5 * sqrt(pi / t) * erf(sqrt(t));
                    const double f1 = t == 0.0 ? 1.0 / 3.0 : (f0 - exp(-t)) / (2.0 * t);
                    const double v = -scale * 2.0 * pi / p;
                    vl += v * f0;
                    vs += 4.0 * alpha[i] * alpha[j] * v *
                          ((1.0 / p + center * (center - b)) * f0 + x * (x - 2.0 * center + b) * f1);
                }
            }
    }
    const double cross = AIM_C_AU * sqrt(q / n);
    const double gap = vl / n - vs / q + 2.0 * AIM_C_AU * AIM_C_AU;
    return vl / n + 2.0 * cross * cross / (gap + hypot(gap, 2.0 * cross));
}

static int check_zero_pair(const aim_kr_gasscf_result *result, double separation)
{
    const double eps[2] = {h2plus_reference(separation, 1), h2plus_reference(separation, -1)};
    const double nn = 1.0 / separation;
    aim_kr_gasscf_report report;
    CHECK(eps[0] < eps[1]);
    CHECK(aim_kr_gasscf_result_report(result, &report) == AIM_OK);
    CHECK(report.ensemble.converged && report.ensemble.n_states == 4u && report.n_determinants == 4);
    CHECK(report.symmetry_scope == AIM_KR_GASSCF_AXIAL_FINITE_SUBGROUP && !report.ensemble.symmetry_restored);
    CHECK(report.n_geometry_operations == 32 && report.n_certified_spatial_operations == 32 &&
          report.n_double_group_elements == 64);
    CHECK(report.ensemble.has_aggregate_energy && fabs(report.ensemble.aggregate_energy_hartree - eps[0] - nn) < 5e-8);
    CHECK(report.zero_weight_root_residual_norm >= 0.0 && report.zero_weight_root_residual_norm < 1e-8);
    const aim_rdm_archive *archive = aim_kr_gasscf_result_rdm_archive(result);
    CHECK(archive && aim_rdm_archive_state_count(archive) == 4u && aim_rdm_archive_record_count(archive) == 8u);
    double pair_density[2][16] = {{0.0}}, pair_imag[2][16] = {{0.0}};
    for (size_t k = 0u; k < 4u; ++k) {
        const size_t level = k / 2u;
        aim_gasscf_ensemble_state_info info;
        aim_kr_gasscf_root_certificate cert;
        aim_rdm_state state;
        aim_rdm_record r;
        CHECK(aim_kr_gasscf_result_state_info(result, k, &info) == AIM_OK);
        CHECK(info.state_id == 91 - (int64_t)k && info.solved && info.converged && info.selected == (k == 2u));
        CHECK(info.has_resolved_sector_ordinal && info.resolved_sector_ordinal == (int64_t)k);
        CHECK(info.raw_weight == (level ? 0.0 : 3.0) && info.normalized_weight == (level ? 0.0 : 0.5));
        CHECK(info.has_physical_energy && fabs(info.physical_energy_hartree - eps[level] - nn) < 5e-8);
        CHECK(info.has_solver_root_value && fabs(info.solver_root_value_hartree - eps[level]) < 5e-8);
        CHECK(aim_kr_gasscf_result_root_certificate(result, k, &cert) == AIM_OK);
        CHECK(cert.has_resolved_sector_ordinal && cert.resolved_sector_ordinal == (int64_t)k);
        CHECK(fabs(cert.eigenvalue_hartree - eps[level]) < 5e-8 && cert.eigen_residual_norm_hartree < 1e-8);
        CHECK(aim_rdm_archive_state_info(archive, k, &state) == AIM_OK && state.state_id == info.state_id);
        CHECK(state.solved && state.converged && state.selected == info.selected && state.has_ensemble_member &&
              state.ensemble_member && state.has_ensemble_weight && state.ensemble_weight == info.raw_weight);
        CHECK(state.has_native_root && state.root_resolved && state.root_index_base == 0 && state.native_root == (int64_t)k);
        CHECK(aim_rdm_archive_record_info(archive, 2u * k, &r) == AIM_OK);
        CHECK(r.rank == 1u && r.bra_state_id == info.state_id && r.ket_state_id == info.state_id);
        CHECK(r.real_values && r.imag_values && r.value_count == 16u && r.trace_verified);
        /* There are no cross-GAS orbital rotations. In native energy order,
         * the independent one-electron equation is (diag(eps)-E) Gamma=0. */
        double residual2 = 0.0, trace = 0.0;
        for (size_t i = 0u; i < 16u; ++i) {
            const double gap = eps[i / 8u] - info.solver_root_value_hartree;
            const double defect = gap * hypot(r.real_values[i], r.imag_values[i]);
            residual2 += defect * defect;
            if (i % 5u == 0u) trace += r.real_values[i];
            pair_density[level][i] += r.real_values[i];
            pair_imag[level][i] += r.imag_values[i];
        }
        CHECK(fabs(trace - 1.0) < 1e-9 && sqrt(residual2) < 5e-8);
    }
    double re[16], im[16], dh[16] = {0.0};
    size_t count = 0u;
    CHECK(aim_kr_gasscf_result_copy_ensemble_rdm(result, 1, 16u, re, im, &count) == AIM_OK && count == 16u);
    for (size_t i = 0u; i < 16u; ++i) {
        const int diagonal = i % 5u == 0u;
        const double ground = diagonal && i < 8u ? 1.0 : 0.0;
        CHECK(hypot(pair_density[0][i] - ground, pair_imag[0][i]) < 1e-8);
        CHECK(hypot(pair_density[1][i] - (diagonal - ground), pair_imag[1][i]) < 1e-8);
        CHECK(hypot(re[i] - 0.5 * ground, im[i]) < 1e-8);
        if (diagonal) dh[i] = i < 8u ? 0.25 : -0.75;
    }
    /* A uniform shift within each doublet changes only the eigenvalues. */
    const double zero[256] = {0.0};
    double dre[16], dim[16], cre[16], cim[16];
    aim_kr_gasscf_response_report cp;
    CHECK(aim_kr_gasscf_result_operator_response(result, dh, zero, zero, zero, 1e-9, 16u, dre, dim,
                                                 16u, cre, cim, &cp) == AIM_OK);
    CHECK(cp.full_double_group_preserved == 1);
    CHECK(cp.n_zero_weight_cp_roots == 2 && cp.zero_root_linear_response_residual_norm < 1e-8);
    CHECK(cp.linear_residual_norm < 1e-8 && fabs(cp.electronic_energy_derivative_hartree - 0.25) < 1e-8);
    for (size_t i = 0u; i < 16u; ++i) CHECK(hypot(dre[i], dim[i]) < 1e-8 && hypot(cre[i], cim[i]) < 1e-8);

    /* An inversion-odd one-body derivative couples the g and u doublets.
     * Complete the real (0,2) element under Theta with its measured phases.
     * The off-diagonal block is a scalar times a unitary, hence every root
     * derivative has norm |V|/gap in any within-doublet gauge. */
    enum { MAX_PRIM = 64 };
    aim_kr_spinor_primitive prim[MAX_PRIM];
    double z[2], zeta[2], xyz[6], basis_re[16 * MAX_PRIM], basis_im[16 * MAX_PRIM], pr[4], pi[4];
    int32_t partner[4];
    CHECK(aim_kr_gasscf_result_copy_spinor_basis(result, 2u, z, zeta, xyz, MAX_PRIM, prim,
                                                 16u * MAX_PRIM, basis_re, basis_im, 4u, partner, pr, pi) == AIM_OK);
    CHECK(partner[0] == 1 && partner[2] == 3);
    const double coupling = 0.125;
    double dhi[16] = {0.0};
    memset(dh, 0, sizeof(dh));
    dh[2] = dh[8] = coupling;
    dh[7] = dh[13] = coupling * (pr[0] * pr[2] + pi[0] * pi[2]);
    dhi[7] = coupling * (pi[0] * pr[2] - pr[0] * pi[2]);
    dhi[13] = -dhi[7];
    CHECK(aim_kr_gasscf_result_operator_response(result, dh, dhi, zero, zero, 1e-9, 16u, dre, dim,
                                                 16u, cre, cim, &cp) == AIM_OK);
    CHECK(!cp.full_double_group_preserved && cp.n_orbital_coordinates == 0 && cp.n_ci_tangents == 4);
    CHECK(cp.n_zero_weight_cp_roots == 2 && cp.zero_root_linear_response_residual_norm < 1e-8);
    CHECK(cp.gradient_rhs_norm > 0.0 && cp.linear_residual_norm < 1e-8);
    CHECK(fabs(cp.electronic_energy_derivative_hartree) < 1e-8);
    for (size_t k = 0u; k < 4u; ++k) {
        double norm2 = 0.0;
        for (size_t row = 0u; row < 4u; ++row) {
            const size_t ix = 4u * row + k;
            CHECK(hypot(dre[ix], dim[ix]) < 1e-10);
            norm2 += cre[ix] * cre[ix] + cim[ix] * cim[ix];
        }
        CHECK(fabs(sqrt(norm2) - coupling / (eps[1] - eps[0])) < 5e-8);
    }
    /* Splitting time-reversed partners is outside this response space. */
    memset(dh, 0, sizeof(dh));
    dh[0] = 1.0;
    dh[5] = -1.0;
    CHECK(aim_kr_gasscf_result_operator_response(result, dh, zero, zero, zero, 1e-9, 16u, dre, dim,
                                                 16u, cre, cim, &cp) == AIM_ERR_UNSUPPORTED);
    CHECK(aim_kr_gasscf_result_report(result, &report) == AIM_OK && report.n_certified_spatial_operations == 32);
    return 1;
}

static int run_zero_pair(void)
{
    const double z[2] = {1.0, 1.0}, xyz[6] = {0.0, 0.0, -0.7, 0.0, 0.0, 0.7};
    const int32_t pair_space[2] = {0, 0};
    const aim_kr_gasscf_spec spec = {
        .operator_kind = AIM_KR_GASSCF_DC, .n_electrons = 1, .n_kramers_pairs = 2,
        .pair_space = pair_space, .n_gas = 1, .gas_norb = {2}, .cum_min = {1}, .cum_max = {1},
        .basis_name = "sto-3g", .c_light = AIM_C_AU, .max_determinants = 4
    };
    aim_gasscf_state_request request[4] = {{0}};
    for (int k = 0; k < 4; ++k) {
        request[k].has_state_id = 1;
        request[k].state_id = 91 - k;
        request[k].irrep_component = -1;
        request[k].ordinal_kind = AIM_GASSCF_ORDINAL_SECTOR_LOCAL;
        request[k].ordinal = k;
        request[k].raw_weight = k < 2 ? 3.0 : 0.0;
        request[k].selected = k == 2;
    }
    aim_gasscf_ensemble_spec *states = NULL;
    if (aim_gasscf_ensemble_spec_create(NULL, 4u, request, NULL, &states) != AIM_OK) return 1;
    aim_kr_gasscf_report report;
    aim_kr_gasscf_result *result = aim_kr_gasscf_from_geometry(NULL, 2, z, xyz, &spec, states, &report);
    aim_gasscf_ensemble_spec_destroy(states);
    if (!result) {
        fprintf(stderr, "KR H2+ zero-pair solve failed, status %d, %s\n", (int)report.ensemble.status, report.detail);
        return 1;
    }
    const int ok = check_zero_pair(result, xyz[5] - xyz[2]);
    aim_kr_gasscf_result_destroy(result);
    return ok ? 0 : 1;
}

int main(void)
{
    /* He+ is an independent one-electron no-pair limit. Public DCG and DCB
     * solves must match the analytic RKB DC energy and have zero pair density;
     * the separate spinor-integral test checks nonzero Gaunt/Breit terms. */
    return run_case(2, AIM_KR_GASSCF_DC) ||
           run_case(1, AIM_KR_GASSCF_DC) ||
           run_case(1, AIM_KR_GASSCF_DCG) ||
           run_case(1, AIM_KR_GASSCF_DCB) ||
           (run_named_corepresentation() ? 0 : 1) ||
           run_zero_pair();
}
