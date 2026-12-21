/*
 * Public KR-SA-GASSCF closed-shell pair-operator contraction controls.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 *
 * Rebuild each exact no-pair operator in the returned native span, then
 * contract it with the public ensemble RDMs. The separate spinor-integral
 * test compares the low-level matrices with an independent molecular reference.
 */

#include "aim_4c_internal.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CHECK(condition, ...) do { \
    if (!(condition)) { \
        fprintf(stderr, "KR pair reference, line %d: ", __LINE__); \
        fprintf(stderr, __VA_ARGS__); \
        fputc('\n', stderr); \
        return 0; \
    } \
} while (0)

static int close_scaled(double got, double want, double atol, double rtol)
{
    return isfinite(got) && isfinite(want) && fabs(got - want) <= atol + rtol * fmax(fabs(got), fabs(want));
}

static double nuclear_repulsion(int32_t n_atoms, const double *z, const double *xyz)
{
    double value = 0.0;
    for (int32_t a = 0; a < n_atoms; ++a)
        for (int32_t b = 0; b < a; ++b) {
            const double dx = xyz[3 * a] - xyz[3 * b];
            const double dy = xyz[3 * a + 1] - xyz[3 * b + 1];
            const double dz = xyz[3 * a + 2] - xyz[3 * b + 2];
            value += z[a] * z[b] / hypot(hypot(dx, dy), dz);
        }
    return value;
}

static const char *operator_name(int32_t operator_kind)
{
    if (operator_kind == AIM_KR_GASSCF_DC) return "DC";
    if (operator_kind == AIM_KR_GASSCF_DCG) return "DCG";
    if (operator_kind == AIM_KR_GASSCF_DCB) return "DCB";
    return "unknown";
}

static int direct_pair_energy(const aim_kr_gasscf_result *result, int32_t operator_kind,
                              int32_t n_electrons, double *total_out, double *pair_out,
                              double *trace1_out, double *trace2_out)
{
    aim_kr_gasscf_certificate certificate;
    CHECK(aim_kr_gasscf_result_certificate(result, &certificate) == AIM_OK,
          "query exact native spinor certificate");
    CHECK(certificate.n_atoms > 0 && certificate.n_spinors == 2 * certificate.n_kramers_pairs &&
          certificate.n_geometry_operations > 0 && certificate.n_spatial_operations > 0 &&
          certificate.n_double_group_elements > 0 && certificate.normalization_verified,
          "closed-shell result retains a normalized finite double-group certificate");
    const size_t n_atoms = (size_t)certificate.n_atoms;
    const size_t n_prim = (size_t)certificate.n_primitives;
    const size_t n_spinors = (size_t)certificate.n_spinors;
    CHECK(n_prim > 0u && n_spinors > 0u && n_spinors <= SIZE_MAX / 4u &&
          n_prim <= SIZE_MAX / (4u * n_spinors),
          "spinor dimensions are bounded");
    const size_t n_coeff = 4u * n_spinors * n_prim;
    CHECK(n_spinors <= SIZE_MAX / n_spinors, "spinor RDM dimensions are bounded");
    const size_t n2 = n_spinors * n_spinors;
    CHECK(n2 <= SIZE_MAX / n2, "two-particle RDM dimensions are bounded");
    const size_t n4 = n2 * n2;
    aim_kr_spinor_primitive *public_prim = (aim_kr_spinor_primitive *)calloc(n_prim, sizeof(*public_prim));
    aim_prim_term *terms = (aim_prim_term *)calloc(n_prim, sizeof(*terms));
    double *z = (double *)calloc(n_atoms, sizeof(*z));
    double *zeta = (double *)calloc(n_atoms, sizeof(*zeta));
    double *xyz = (double *)calloc(3u * n_atoms, sizeof(*xyz));
    double *coeff_re = (double *)calloc(n_coeff, sizeof(*coeff_re));
    double *coeff_im = (double *)calloc(n_coeff, sizeof(*coeff_im));
    double *gamma1_re = (double *)calloc(n2, sizeof(*gamma1_re));
    double *gamma1_im = (double *)calloc(n2, sizeof(*gamma1_im));
    double *gamma2_re = (double *)calloc(n4, sizeof(*gamma2_re));
    double *gamma2_im = (double *)calloc(n4, sizeof(*gamma2_im));
    int32_t *partner = (int32_t *)calloc(n_spinors, sizeof(*partner));
    double *phase_re = (double *)calloc(n_spinors, sizeof(*phase_re));
    double *phase_im = (double *)calloc(n_spinors, sizeof(*phase_im));
    int ok = 0;
    aim_4c_spinor_integrals integrals;
    memset(&integrals, 0, sizeof(integrals));
    int have_integrals = 0;
    if (!public_prim || !terms || !z || !zeta || !xyz || !coeff_re || !coeff_im || !gamma1_re || !gamma1_im ||
        !gamma2_re || !gamma2_im || !partner || !phase_re || !phase_im) {
        fprintf(stderr, "KR pair reference: allocate exact spinor/RDM copies\n");
        goto done;
    }
    if (aim_kr_gasscf_result_copy_spinor_basis(result, n_atoms, z, zeta, xyz,
                                               n_prim, public_prim, n_coeff, coeff_re, coeff_im,
                                               n_spinors, partner, phase_re, phase_im) != AIM_OK) {
        fprintf(stderr, "KR pair reference: copy exact optimized native spinor basis\n");
        goto done;
    }
    for (size_t k = 0u; k < n_prim; ++k) {
        memcpy(terms[k].center, public_prim[k].center, sizeof(terms[k].center));
        terms[k].alpha = public_prim[k].exponent;
        terms[k].weight = public_prim[k].weight;
        memcpy(terms[k].exp_xyz, public_prim[k].powers, sizeof(terms[k].exp_xyz));
    }
    size_t count = 0u;
    if (aim_kr_gasscf_result_copy_ensemble_rdm(result, 1, n2, gamma1_re, gamma1_im, &count) != AIM_OK || count != n2 ||
        aim_kr_gasscf_result_copy_ensemble_rdm(result, 2, n4, gamma2_re, gamma2_im, &count) != AIM_OK || count != n4) {
        fprintf(stderr, "KR pair reference: copy ensemble RDMs\n");
        goto done;
    }

    aim_wfn molecule;
    memset(&molecule, 0, sizeof(molecule));
    molecule.n_atoms = certificate.n_atoms;
    molecule.atomic_Z = z;
    molecule.nuclear_zeta = zeta;
    molecule.atom_xyz = xyz;
    const aim_4c_spinor_span span = {
        .n_primitives = certificate.n_primitives,
        .n_spinors = certificate.n_spinors,
        .terms = terms,
        .coefficient_re = coeff_re,
        .coefficient_im = coeff_im,
        .positive_energy = 1,
        .fixed_projector = 1,
        .kinetic_balance = AIM_4C_KB_RKB,
        .c_light = certificate.c_light,
        .orthonormal_tolerance = 2e-8,
        .n_kramers_pairs = certificate.n_kramers_pairs,
        .time_reverse_partner = partner,
        .time_reverse_phase_re = phase_re,
        .time_reverse_phase_im = phase_im,
        .span_source = "public KR closed-shell result"
    };
    const int32_t irc = aim_4c_spinor_integrals_build(&molecule, &span, operator_kind, &integrals);
    if (irc != AIM_OK) {
        fprintf(stderr, "KR pair reference: rebuild exact no-pair operator %d (status=%d)\n", operator_kind, irc);
        goto done;
    }
    have_integrals = 1;
    double one = 0.0, pair = 0.0;
    for (size_t ix = 0u; ix < n2; ++ix)
        one += integrals.h_re[ix] * gamma1_re[ix] - integrals.h_im[ix] * gamma1_im[ix];
    for (size_t ix = 0u; ix < n4; ++ix)
        pair += 0.25 * (integrals.g_re[ix] * gamma2_re[ix] - integrals.g_im[ix] * gamma2_im[ix]);
    double trace1_re = 0.0, trace1_im = 0.0, trace2_re = 0.0, trace2_im = 0.0;
    for (size_t p = 0u; p < n_spinors; ++p) {
        const size_t diagonal = p * n_spinors + p;
        trace1_re += gamma1_re[diagonal];
        trace1_im += gamma1_im[diagonal];
        /* The documented Gamma2[p,r,q,s] ordering gives Tr(Gamma2)=N(N-1). */
        for (size_t r = 0u; r < n_spinors; ++r) {
            const size_t pair_diagonal = ((p * n_spinors + r) * n_spinors + p) * n_spinors + r;
            trace2_re += gamma2_re[pair_diagonal];
            trace2_im += gamma2_im[pair_diagonal];
        }
    }
    const double expected_trace2 = (double)n_electrons * (double)(n_electrons - 1);
    if (!(fabs(one) > 1.0 && isfinite(pair) && fabs(pair) > 1e-12)) {
        fprintf(stderr, "KR pair reference: direct contraction lacks a finite nonzero pair term "
                        "(one=%.15g pair=%.15g)\n", one, pair);
        goto done;
    }
    if (!close_scaled(trace1_re, (double)n_electrons, 1e-8, 0.0) || fabs(trace1_im) > 1e-8 ||
        !close_scaled(trace2_re, expected_trace2, 1e-8, 0.0) || fabs(trace2_im) > 1e-8) {
        fprintf(stderr, "KR pair reference: RDM traces are inconsistent (tr1=%.15g%+.3gi tr2=%.15g%+.3gi)\n",
                trace1_re, trace1_im, trace2_re, trace2_im);
        goto done;
    }
    *pair_out = pair;
    *total_out = one + pair + nuclear_repulsion(certificate.n_atoms, z, xyz);
    *trace1_out = trace1_re;
    *trace2_out = trace2_re;
    ok = 1;

done:
    if (have_integrals) aim_4c_spinor_integrals_free(&integrals);
    free(public_prim); free(terms); free(z); free(zeta); free(xyz); free(coeff_re); free(coeff_im);
    free(gamma1_re); free(gamma1_im); free(gamma2_re); free(gamma2_im);
    free(partner); free(phase_re); free(phase_im);
    return ok;
}

static int run_operator(int32_t operator_kind, int32_t n_atoms, const double *z, const double *xyz,
                        int32_t n_electrons, int32_t n_kramers_pairs, int32_t max_determinants,
                        const char *basis_name, double *energy_out, double *pair_out)
{
    const int32_t pair_space[2] = {0, 0};
    aim_kr_gasscf_spec spec;
    memset(&spec, 0, sizeof(spec));
    spec.operator_kind = operator_kind;
    spec.n_electrons = n_electrons;
    spec.n_kramers_pairs = n_kramers_pairs;
    spec.pair_space = pair_space;
    spec.n_gas = 1;
    spec.gas_norb[0] = n_kramers_pairs;
    spec.cum_min[0] = n_electrons;
    spec.cum_max[0] = n_electrons;
    spec.basis_name = basis_name;
    spec.c_light = AIM_C_AU;
    spec.max_determinants = max_determinants;
    const aim_gasscf_state_request request = {
        .has_state_id = 1, .state_id = 205, .irrep_component = -1,
        .ordinal_kind = AIM_GASSCF_ORDINAL_SECTOR_LOCAL, .ordinal = 0,
        .ordinal_index_base = 0, .raw_weight = 1.0, .selected = 1
    };
    aim_gasscf_ensemble_spec *states = NULL;
    CHECK(aim_gasscf_ensemble_spec_create(NULL, 1u, &request, NULL, &states) == AIM_OK,
          "create one-root closed-shell request for operator %d", operator_kind);
    aim_kr_gasscf_report report;
    aim_kr_gasscf_result *result = aim_kr_gasscf_from_geometry(NULL, n_atoms, z, xyz, &spec, states, &report);
    aim_gasscf_ensemble_spec_destroy(states);
    CHECK(result && report.ensemble.status == AIM_OK && report.ensemble.converged &&
          report.operator_kind == operator_kind && report.ensemble.n_states == 1u &&
          report.n_determinants == max_determinants,
          "public KR operator %d converges the requested closed-shell state (status=%d, %s)",
          operator_kind, report.ensemble.status, report.detail);
    if (n_atoms == 1) {
        CHECK(report.n_geometry_operations == 48 && report.n_certified_spatial_operations == 48 &&
              report.n_double_group_elements == 96 && report.symmetry_scope == AIM_KR_GASSCF_ATOMIC_FINITE_SUBGROUP,
              "one-shell He retains its complete finite atomic subgroup");
    } else if (n_atoms == 2) {
        CHECK(report.n_geometry_operations == 32 && report.n_certified_spatial_operations == 32 &&
              report.n_double_group_elements == 64 && report.symmetry_scope == AIM_KR_GASSCF_AXIAL_FINITE_SUBGROUP,
              "H2 retains its complete finite axial subgroup");
    }
    double direct_total = NAN, direct_pair = NAN, trace1 = NAN, trace2 = NAN;
    const int direct_ok = direct_pair_energy(result, operator_kind, n_electrons,
                                             &direct_total, &direct_pair, &trace1, &trace2);
    CHECK(direct_ok, "direct operator/RDM contraction for operator %d", operator_kind);
    CHECK(close_scaled(report.ensemble.aggregate_energy_hartree, direct_total, 5e-8, 5e-9),
          "public energy %.15g matches independent pair contraction %.15g for operator %d",
          report.ensemble.aggregate_energy_hartree, direct_total, operator_kind);
    printf("KR_PAIR_RESULT system=%s operator=%s n_determinants=%d group=%s symmetry_scope=%d "
           "geometry_ops=%d spatial_ops=%d double_group=%d "
           "E_public=%.15g E_direct=%.15g V_pair=%.15g Tr_Gamma1=%.15g Tr_Gamma2=%.15g\n",
           n_atoms == 1 ? "He" : "H2", operator_name(operator_kind), (int)report.n_determinants,
           report.spatial_group, (int)report.symmetry_scope, (int)report.n_geometry_operations,
           (int)report.n_certified_spatial_operations, (int)report.n_double_group_elements,
           report.ensemble.aggregate_energy_hartree, direct_total, direct_pair, trace1, trace2);
    *energy_out = direct_total;
    *pair_out = direct_pair;
    aim_kr_gasscf_result_destroy(result);
    return 1;
}

static void add_time_even_pair_hopping(int32_t n_spinors, int32_t first_a, int32_t first_b,
                                       const int32_t *partner, const double *phase_re,
                                       const double *phase_im, double value,
                                       double *dh_re, double *dh_im)
{
    const int32_t second_a = partner[first_a], second_b = partner[first_b];
    dh_re[(size_t)first_a * (size_t)n_spinors + (size_t)first_b] += value;
    dh_re[(size_t)first_b * (size_t)n_spinors + (size_t)first_a] += value;
    const double partner_re = value * (phase_re[first_a] * phase_re[first_b] +
                                       phase_im[first_a] * phase_im[first_b]);
    const double partner_im = value * (phase_im[first_a] * phase_re[first_b] -
                                       phase_re[first_a] * phase_im[first_b]);
    dh_re[(size_t)second_a * (size_t)n_spinors + (size_t)second_b] += partner_re;
    dh_im[(size_t)second_a * (size_t)n_spinors + (size_t)second_b] += partner_im;
    dh_re[(size_t)second_b * (size_t)n_spinors + (size_t)second_a] += partner_re;
    dh_im[(size_t)second_b * (size_t)n_spinors + (size_t)second_a] -= partner_im;
}

static int run_split_gas_joint_response(void)
{
    /* Four unequal edge lengths certify C1 without a symmetry override. The
     * two active one-pair GAS spaces permit one or two electrons in GAS0 and
     * exactly two cumulatively: four (1,1) determinants plus one doubly
     * occupied GAS0 determinant. */
    enum { N_ATOMS = 4, N_PAIRS = 4, N_SPINORS = 8, N_DET = 5, N_STATES = 5,
           MAX_PRIM = 256, MAX_COEFF = 4 * N_SPINORS * MAX_PRIM };
    const double z[N_ATOMS] = {1.0, 1.0, 1.0, 1.0};
    const double xyz[3 * N_ATOMS] = {
        0.0, 0.0, 0.0,
        1.1, 0.1, 0.0,
       -0.2, 1.3, 0.2,
        0.3,-0.4, 1.7
    };
    const int32_t pair_space[N_PAIRS] = {0, 1, 2, 2};
    const aim_kr_gasscf_spec spec = {
        .operator_kind = AIM_KR_GASSCF_DCB, .n_electrons = 2, .n_kramers_pairs = N_PAIRS,
        .pair_space = pair_space, .n_gas = 2, .gas_norb = {1, 1},
        .cum_min = {1, 2}, .cum_max = {2, 2},
        .basis_name = "sto-3g", .c_light = AIM_C_AU, .max_determinants = N_DET
    };
    const aim_gasscf_state_request request[N_STATES] = {
        {.has_state_id = 1, .state_id = 501, .irrep_component = -1,
         .ordinal_kind = AIM_GASSCF_ORDINAL_SECTOR_LOCAL, .ordinal = 0,
         .ordinal_index_base = 0, .raw_weight = 4.0, .selected = 1},
        {.has_state_id = 1, .state_id = 502, .irrep_component = -1,
         .ordinal_kind = AIM_GASSCF_ORDINAL_SECTOR_LOCAL, .ordinal = 1,
         .ordinal_index_base = 0, .raw_weight = 1.0},
        {.has_state_id = 1, .state_id = 503, .irrep_component = -1,
         .ordinal_kind = AIM_GASSCF_ORDINAL_SECTOR_LOCAL, .ordinal = 2,
         .ordinal_index_base = 0, .raw_weight = 1.0},
        {.has_state_id = 1, .state_id = 504, .irrep_component = -1,
         .ordinal_kind = AIM_GASSCF_ORDINAL_SECTOR_LOCAL, .ordinal = 3,
         .ordinal_index_base = 0, .raw_weight = 1.0},
        {.has_state_id = 1, .state_id = 505, .irrep_component = -1,
         .ordinal_kind = AIM_GASSCF_ORDINAL_SECTOR_LOCAL, .ordinal = 4,
         .ordinal_index_base = 0, .raw_weight = 1.0}
    };
    aim_gasscf_ensemble_spec *states = NULL;
    CHECK(aim_gasscf_ensemble_spec_create(NULL, N_STATES, request, NULL, &states) == AIM_OK,
          "create complete five-root H4(2+) split-GAS mixture");
    aim_kr_gasscf_report report;
    aim_kr_gasscf_result *result = aim_kr_gasscf_from_geometry(NULL, N_ATOMS, z, xyz, &spec, states, &report);
    aim_gasscf_ensemble_spec_destroy(states);
    CHECK(result != NULL && report.ensemble.status == AIM_OK && report.ensemble.converged,
          "naturally certified C1 split-GAS solve converges (status=%d, %s)",
          report.ensemble.status, report.detail);
    CHECK(report.n_geometry_operations == 1 && report.n_certified_spatial_operations == 1 &&
          report.n_double_group_elements == 2 && strcmp(report.spatial_group, "C1") == 0,
          "irregular noncoplanar geometry retains the automatically certified C1 double group");
    CHECK(report.n_kramers_pairs == N_PAIRS && report.n_determinants == N_DET &&
          report.ensemble.n_states == N_STATES,
          "split-GAS sector has four Kramers pairs and all five determinants/roots");
    CHECK(report.n_ci_tangents == 4,
          "complete square five-root frame has exactly four unequal-weight Kramers-covariant CI coordinates");

    double weight_sum = 0.0, root_energy[N_STATES];
    for (size_t k = 0u; k < N_STATES; ++k) {
        aim_gasscf_ensemble_state_info state;
        aim_kr_gasscf_root_certificate root;
        CHECK(aim_kr_gasscf_result_state_info(result, k, &state) == AIM_OK &&
              state.has_resolved_sector_ordinal && state.resolved_sector_ordinal == (int64_t)k &&
              state.has_solver_root_value && isfinite(state.solver_root_value_hartree) &&
              state.normalized_weight == (k == 0u ? 0.5 : 0.125),
              "root %zu has its complete-bundle ordinal and normalized mixture weight", k);
        root_energy[k] = state.solver_root_value_hartree;
        weight_sum += state.normalized_weight;
        CHECK(aim_kr_gasscf_result_root_certificate(result, k, &root) == AIM_OK &&
              root.has_resolved_sector_ordinal && root.resolved_sector_ordinal == (int64_t)k &&
              !root.has_cutoff_gap,
              "root %zu belongs to the complete five-state determinant sector", k);
    }
    CHECK(fabs(weight_sum - 1.0) < 1e-15, "complete-root mixture weights sum to one");
    double root0_gap = INFINITY;
    for (size_t k = 1u; k < N_STATES; ++k)
        root0_gap = fmin(root0_gap, fabs(root_energy[k] - root_energy[0]));
    CHECK(root0_gap > 1e-8,
          "the uniquely weighted lowest root is separated from equal-weight excited roots");

    double direct_energy = NAN, pair_energy = NAN, trace1 = NAN, trace2 = NAN;
    CHECK(direct_pair_energy(result, AIM_KR_GASSCF_DCB, 2, &direct_energy, &pair_energy,
                             &trace1, &trace2),
          "rebuild and independently contract the exact DCB operator/RDM");
    CHECK(close_scaled(report.ensemble.aggregate_energy_hartree, direct_energy, 5e-8, 5e-9),
          "split-GAS public energy %.15g matches direct native contraction %.15g",
          report.ensemble.aggregate_energy_hartree, direct_energy);

    aim_kr_gasscf_certificate certificate;
    CHECK(aim_kr_gasscf_result_certificate(result, &certificate) == AIM_OK &&
          certificate.n_spinors == N_SPINORS && certificate.n_kramers_pairs == N_PAIRS,
          "native positive-energy span has the expected complete Kramers-pair dimension");
    aim_kr_spinor_primitive primitive[MAX_PRIM];
    double basis_re[MAX_COEFF], basis_im[MAX_COEFF];
    double basis_z[N_ATOMS], basis_zeta[N_ATOMS], basis_xyz[3 * N_ATOMS];
    int32_t partner[N_SPINORS], first[N_PAIRS], n_first = 0;
    double phase_re[N_SPINORS], phase_im[N_SPINORS];
    CHECK(certificate.n_primitives > 0 && certificate.n_primitives <= MAX_PRIM &&
          aim_kr_gasscf_result_copy_spinor_basis(result, N_ATOMS, basis_z, basis_zeta, basis_xyz,
                                                 MAX_PRIM, primitive, MAX_COEFF, basis_re, basis_im,
                                                 N_SPINORS, partner, phase_re, phase_im) == AIM_OK,
          "copy the exact returned positive-energy span and Kramers phases");
    for (int32_t p = 0; p < N_SPINORS; ++p)
        if (partner[p] > p && n_first < N_PAIRS) first[n_first++] = p;
    CHECK(n_first == N_PAIRS, "recover all native Kramers pairs in canonical order");

    const size_t n2 = (size_t)N_SPINORS * (size_t)N_SPINORS;
    const size_t nvec = (size_t)N_DET * (size_t)N_STATES;
    double dh_re[N_SPINORS * N_SPINORS] = {0.0};
    double dh_im[N_SPINORS * N_SPINORS] = {0.0};
    double zero_g_re[N_SPINORS * N_SPINORS * N_SPINORS * N_SPINORS] = {0.0};
    double zero_g_im[N_SPINORS * N_SPINORS * N_SPINORS * N_SPINORS] = {0.0};
    double orbital_re[N_SPINORS * N_SPINORS], orbital_im[N_SPINORS * N_SPINORS];
    double ci_re[N_DET * N_STATES], ci_im[N_DET * N_STATES];
    double gamma1_re[N_SPINORS * N_SPINORS], gamma1_im[N_SPINORS * N_SPINORS];
    size_t rdm_count = 0u;
    /* The diagonal GAS contrast and phase-completed hopping are both
     * time-even. Hopping connects the allowed occupancy patterns, while the
     * diagonal part also gives a finite direct ensemble derivative. */
    const int32_t first0 = first[0], first1 = first[1];
    dh_re[(size_t)first0 * N_SPINORS + (size_t)first0] = 0.23;
    dh_re[(size_t)partner[first0] * N_SPINORS + (size_t)partner[first0]] = 0.23;
    dh_re[(size_t)first1 * N_SPINORS + (size_t)first1] = 0.17;
    dh_re[(size_t)partner[first1] * N_SPINORS + (size_t)partner[first1]] = 0.17;
    add_time_even_pair_hopping(N_SPINORS, first0, first1, partner, phase_re, phase_im,
                               0.04, dh_re, dh_im);
    aim_kr_gasscf_response_report response;
    const int32_t response_status = aim_kr_gasscf_result_operator_response(
        result, dh_re, dh_im, zero_g_re, zero_g_im, 1e-9, n2, orbital_re, orbital_im,
        nvec, ci_re, ci_im, &response);
    CHECK(response_status == AIM_OK && response.status == AIM_OK,
          "analytic split-GAS operator response succeeds (status=%d, %s)", response_status, response.detail);
    CHECK(response.n_orbital_coordinates > 0 && response.n_ci_tangents == 4 &&
          response.n_zero_weight_cp_roots == 0 && response.full_double_group_preserved == 1,
          "complete positive-weight bundle retains all four CI response coordinates and no zero-weight external roots");
    CHECK(response.orbital_generator_count == n2 && response.ci_coefficient_count == nvec,
          "analytic response reports the full spinor-generator and five-root CI output shapes");
    double orbital_norm2 = 0.0, ci_norm2 = 0.0, direct_derivative = 0.0, archive_derivative = 0.0;
    for (size_t ix = 0u; ix < n2; ++ix)
        orbital_norm2 += orbital_re[ix] * orbital_re[ix] + orbital_im[ix] * orbital_im[ix];
    for (size_t ix = 0u; ix < nvec; ++ix)
        ci_norm2 += ci_re[ix] * ci_re[ix] + ci_im[ix] * ci_im[ix];
    CHECK(sqrt(orbital_norm2) > 1e-9 && sqrt(ci_norm2) > 1e-9 && response.gradient_rhs_norm > 1e-9 &&
          response.linear_residual_norm < 1e-8,
          "the same perturbation produces nonzero coupled orbital and CI responses with a closed linear residual");
    CHECK(aim_kr_gasscf_result_copy_ensemble_rdm(result, 1, n2, gamma1_re, gamma1_im,
                                                 &rdm_count) == AIM_OK && rdm_count == n2,
          "copy the public ensemble one-particle RDM");
    for (size_t ix = 0u; ix < n2; ++ix)
        direct_derivative += dh_re[ix] * gamma1_re[ix] - dh_im[ix] * gamma1_im[ix];
    const aim_rdm_archive *archive = aim_kr_gasscf_result_rdm_archive(result);
    CHECK(archive != NULL && aim_rdm_archive_state_count(archive) == N_STATES &&
          aim_rdm_archive_record_count(archive) == 2u * N_STATES,
          "the complete root bundle retains state-specific one- and two-particle RDM records");
    for (size_t root = 0u; root < N_STATES; ++root) {
        aim_gasscf_ensemble_state_info state;
        aim_rdm_record record;
        CHECK(aim_kr_gasscf_result_state_info(result, root, &state) == AIM_OK &&
              aim_rdm_archive_record_info(archive, 2u * root, &record) == AIM_OK &&
              record.rank == 1u && record.value_count == n2 && record.trace_verified &&
              record.real_values && record.imag_values,
              "state %zu has a trace-verified analytic Gamma1 record", root);
        for (size_t ix = 0u; ix < n2; ++ix)
            archive_derivative += state.normalized_weight *
                (dh_re[ix] * record.real_values[ix] - dh_im[ix] * record.imag_values[ix]);
    }
    CHECK(fabs(direct_derivative) > 1e-6 &&
          close_scaled(archive_derivative, direct_derivative, 1e-10, 1e-10) &&
          close_scaled(response.electronic_energy_derivative_hartree, archive_derivative, 1e-8, 1e-8),
          "response derivative %.15g matches direct state-RDM contraction %.15g and ensemble contraction %.15g",
          response.electronic_energy_derivative_hartree, archive_derivative, direct_derivative);
    printf("KR_SPLIT_RESPONSE system=H4(2+) group=%s determinants=%d roots=%d weights=0.5,0.125x4 sum=%.9g "
           "root0_gap=%.9g "
           "orbital_tangents=%d ci_tangents=%d zero_weight_cp=%d orbital_norm=%.9g ci_norm=%.9g "
           "dE_response=%.15g dE_state_RDM=%.15g dE_ensemble_RDM=%.15g "
           "E_direct=%.15g Tr_Gamma1=%.9g Tr_Gamma2=%.9g\n",
           report.spatial_group, (int)report.n_determinants, N_STATES, weight_sum, root0_gap,
           (int)response.n_orbital_coordinates, (int)response.n_ci_tangents,
           (int)response.n_zero_weight_cp_roots, sqrt(orbital_norm2), sqrt(ci_norm2),
           response.electronic_energy_derivative_hartree, archive_derivative, direct_derivative,
           direct_energy, trace1, trace2);
    aim_kr_gasscf_result_destroy(result);
    return 1;
}

int main(void)
{
    const double he_z[1] = {2.0}, he_xyz[3] = {0.0, 0.0, 0.0};
    const double h2_z[2] = {1.0, 1.0}, h2_xyz[6] = {0.0, 0.0, -0.7, 0.0, 0.0, 0.7};
    double energy_dc = NAN, energy_dcg = NAN, energy_dcb = NAN;
    double pair_dc = NAN, pair_dcg = NAN, pair_dcb = NAN;
    if (!run_operator(AIM_KR_GASSCF_DC, 1, he_z, he_xyz, 2, 1, 1, "sto-3g", &energy_dc, &pair_dc) ||
        !run_operator(AIM_KR_GASSCF_DCG, 1, he_z, he_xyz, 2, 1, 1, "sto-3g", &energy_dcg, &pair_dcg) ||
        !run_operator(AIM_KR_GASSCF_DCB, 1, he_z, he_xyz, 2, 1, 1, "sto-3g", &energy_dcb, &pair_dcb)) return 1;
    if (!(fabs(pair_dcg - pair_dc) > 1e-12)) {
        fprintf(stderr, "KR pair reference: Gaunt did not change closed-shell pair energy (DC %.15g DCG %.15g)\n",
                pair_dc, pair_dcg);
        return 1;
    }
    if (!(close_scaled(pair_dcb, pair_dcg, 1e-12, 1e-12) &&
          close_scaled(energy_dcb, energy_dcg, 1e-12, 1e-12))) {
        fprintf(stderr, "KR pair reference: one-shell He Breit expectation is not zero "
                        "(DCG %.15g DCB %.15g)\n", pair_dcg, pair_dcb);
        return 1;
    }
    printf("KR_PAIR_CORRECTIONS system=He delta_G=%.15g delta_Breit=%.15g\n",
           energy_dcg - energy_dc, energy_dcb - energy_dcg);
    double h2_energy_dc = NAN, h2_energy_dcg = NAN, h2_energy_dcb = NAN;
    double h2_pair_dc = NAN, h2_pair_dcg = NAN, h2_pair_dcb = NAN;
    if (!run_operator(AIM_KR_GASSCF_DC, 2, h2_z, h2_xyz, 2, 2, 6, "sto-3g",
                      &h2_energy_dc, &h2_pair_dc) ||
        !run_operator(AIM_KR_GASSCF_DCG, 2, h2_z, h2_xyz, 2, 2, 6, "sto-3g",
                      &h2_energy_dcg, &h2_pair_dcg) ||
        !run_operator(AIM_KR_GASSCF_DCB, 2, h2_z, h2_xyz, 2, 2, 6, "sto-3g",
                      &h2_energy_dcb, &h2_pair_dcb)) return 1;
    if (!(fabs(h2_pair_dcg - h2_pair_dc) > 1e-12 && fabs(h2_pair_dcb - h2_pair_dcg) > 1e-12 &&
          fabs(h2_energy_dcg - h2_energy_dc) > 1e-12 && fabs(h2_energy_dcb - h2_energy_dcg) > 1e-12)) {
        fprintf(stderr, "KR pair reference: H2 full-CAS pair energies do not distinguish DC/DCG/DCB "
                        "(%.15g %.15g %.15g)\n", h2_pair_dc, h2_pair_dcg, h2_pair_dcb);
        return 1;
    }
    printf("KR_PAIR_CORRECTIONS system=H2 delta_G=%.15g delta_Breit=%.15g\n",
           h2_energy_dcg - h2_energy_dc, h2_energy_dcb - h2_energy_dcg);
    if (!run_split_gas_joint_response()) return 1;
    puts("PASS: KR pair contractions for He/H2 and split-GAS joint analytic response for H4(2+)");
    return 0;
}
