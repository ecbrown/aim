/*
 * Public KR-SA-GASSCF pair-operator and analytic-response controls.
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

typedef struct kr_test_complex {
    double re;
    double im;
} kr_test_complex;

static kr_test_complex kr_test_complex_mul(kr_test_complex a, kr_test_complex b)
{
    const kr_test_complex product = {a.re * b.re - a.im * b.im,
                                     a.re * b.im + a.im * b.re};
    return product;
}

/* Independently recover the solver's native-to-optimized orbital unitary from
 * the common RKB primitive metric. The public RDM archive is in the optimized
 * spinor basis, while operator-response inputs are in the fixed native basis. */
static int recover_native_to_optimized_unitary(
    int32_t n_atoms, const double *nuclear_charges, const double *atom_xyz_bohr,
    const char *basis_name, size_t n_primitives,
    const aim_kr_spinor_primitive *optimized_primitives,
    const double *optimized_coefficient_re, const double *optimized_coefficient_im,
    int32_t n_spinors, const int32_t *optimized_partner,
    const double *optimized_phase_re, const double *optimized_phase_im,
    double *unitary_re, double *unitary_im,
    double *unitarity_defect_out, double *coefficient_residual_out)
{
    if (n_atoms <= 0 || !nuclear_charges || !atom_xyz_bohr || !basis_name || n_primitives == 0u ||
        n_primitives > (size_t)INT32_MAX || !optimized_primitives || !optimized_coefficient_re ||
        !optimized_coefficient_im || n_spinors < 2 || !optimized_partner || !optimized_phase_re ||
        !optimized_phase_im || !unitary_re || !unitary_im || !unitarity_defect_out ||
        !coefficient_residual_out) return 0;

    aim_4c_native_span native;
    memset(&native, 0, sizeof(native));
    int32_t *ao_term_off = NULL;
    double *primitive_overlap = NULL;
    int ok = 0;
    const aim_4c_native_span_options options = {
        .basis_name = basis_name,
        .nuclear_zeta = NULL,
        .c_light = AIM_C_AU,
        .overlap_relative_cutoff = 0.0,
        .gap_minimum = 0.0,
        .eigensolver_tolerance = 0.0
    };
    if (aim_4c_native_span_build(NULL, n_atoms, nuclear_charges, atom_xyz_bohr,
                                 &options, &native) != AIM_OK ||
        native.span.n_primitives != (int32_t)n_primitives || native.span.n_spinors != n_spinors ||
        !native.span.coefficient_re || !native.span.coefficient_im || !native.terms ||
        !native.molecule || !native.molecule->nao) {
        fprintf(stderr, "KR response frame reference: rebuild the exact native positive-energy span\n");
        goto cleanup;
    }
    for (size_t primitive = 0u; primitive < n_primitives; ++primitive) {
        const aim_prim_term *native_term = &native.terms[primitive];
        const aim_kr_spinor_primitive *optimized_term = &optimized_primitives[primitive];
        if (!close_scaled(native_term->alpha, optimized_term->exponent, 1e-14, 1e-14) ||
            !close_scaled(native_term->weight, optimized_term->weight, 1e-14, 1e-14)) {
            fprintf(stderr, "KR response frame reference: primitive %zu changed between native and optimized spans\n",
                    primitive);
            goto cleanup;
        }
        for (size_t axis = 0u; axis < 3u; ++axis) {
            if (!close_scaled(native_term->center[axis], optimized_term->center[axis], 1e-14, 1e-14) ||
                native_term->exp_xyz[axis] != optimized_term->powers[axis]) {
                fprintf(stderr, "KR response frame reference: primitive %zu metadata differs at axis %zu\n",
                        primitive, axis);
                goto cleanup;
            }
        }
    }
    for (int32_t p = 0; p < n_spinors; ++p) {
        if (optimized_partner[p] != native.time_reverse_partner[p] ||
            !close_scaled(optimized_phase_re[p], native.time_reverse_phase_re[p], 1e-14, 1e-14) ||
            !close_scaled(optimized_phase_im[p], native.time_reverse_phase_im[p], 1e-14, 1e-14)) {
            fprintf(stderr, "KR response frame reference: native spinor ordering/Kramers phase differs at %d\n", p);
            goto cleanup;
        }
    }

    if (n_primitives + 1u > SIZE_MAX / sizeof(*ao_term_off) ||
        n_primitives > SIZE_MAX / n_primitives / sizeof(*primitive_overlap)) goto cleanup;
    ao_term_off = (int32_t *)malloc((n_primitives + 1u) * sizeof(*ao_term_off));
    primitive_overlap = (double *)calloc(n_primitives * n_primitives, sizeof(*primitive_overlap));
    if (!ao_term_off || !primitive_overlap) goto cleanup;
    for (size_t primitive = 0u; primitive < n_primitives; ++primitive)
        ao_term_off[primitive] = (int32_t)primitive;
    ao_term_off[n_primitives] = (int32_t)n_primitives;
    aim_wfn primitive_basis = *native.molecule;
    primitive_basis.nao = (int32_t)n_primitives;
    primitive_basis.ao_term_off = ao_term_off;
    primitive_basis.terms = native.terms;
    if (aim_md_int1e(&primitive_basis, primitive_overlap, NULL, NULL) != AIM_OK) {
        fprintf(stderr, "KR response frame reference: build the RKB primitive overlap metric\n");
        goto cleanup;
    }

    const size_t n = (size_t)n_spinors;
    for (size_t p = 0u; p < n; ++p)
        for (size_t q = 0u; q < n; ++q) {
            double re = 0.0, im = 0.0;
            for (size_t mu = 0u; mu < n_primitives; ++mu)
                for (size_t nu = 0u; nu < n_primitives; ++nu) {
                    const double metric = primitive_overlap[mu * n_primitives + nu];
                    for (size_t component = 0u; component < 4u; ++component) {
                        const size_t native_ix = (mu * 4u + component) * n + p;
                        const size_t optimized_ix = (nu * 4u + component) * n + q;
                        const double ar = native.span.coefficient_re[native_ix];
                        const double ai = native.span.coefficient_im[native_ix];
                        const double br = optimized_coefficient_re[optimized_ix];
                        const double bi = optimized_coefficient_im[optimized_ix];
                        re += metric * (ar * br + ai * bi);
                        im += metric * (ar * bi - ai * br);
                    }
                }
            unitary_re[p * n + q] = re;
            unitary_im[p * n + q] = im;
        }

    double unitary_defect = 0.0;
    for (size_t p = 0u; p < n; ++p)
        for (size_t q = 0u; q < n; ++q) {
            double re = 0.0, im = 0.0;
            for (size_t k = 0u; k < n; ++k) {
                const size_t kp = k * n + p, kq = k * n + q;
                re += unitary_re[kp] * unitary_re[kq] + unitary_im[kp] * unitary_im[kq];
                im += unitary_re[kp] * unitary_im[kq] - unitary_im[kp] * unitary_re[kq];
            }
            const double target = p == q ? 1.0 : 0.0;
            const double defect = hypot(re - target, im);
            if (!isfinite(defect)) goto cleanup;
            if (defect > unitary_defect) unitary_defect = defect;
        }

    double max_coefficient = 0.0, max_coefficient_residual = 0.0;
    for (size_t primitive = 0u; primitive < n_primitives; ++primitive)
        for (size_t component = 0u; component < 4u; ++component)
            for (size_t q = 0u; q < n; ++q) {
                const size_t optimized_ix = (primitive * 4u + component) * n + q;
                double re = 0.0, im = 0.0;
                for (size_t p = 0u; p < n; ++p) {
                    const size_t native_ix = (primitive * 4u + component) * n + p;
                    const kr_test_complex a = {native.span.coefficient_re[native_ix],
                                               native.span.coefficient_im[native_ix]};
                    const kr_test_complex b = {unitary_re[p * n + q], unitary_im[p * n + q]};
                    const kr_test_complex product = kr_test_complex_mul(a, b);
                    re += product.re;
                    im += product.im;
                }
                const double opt_re = optimized_coefficient_re[optimized_ix];
                const double opt_im = optimized_coefficient_im[optimized_ix];
                const double coeff_abs = hypot(opt_re, opt_im);
                const double residual = hypot(re - opt_re, im - opt_im);
                if (!isfinite(residual)) goto cleanup;
                if (coeff_abs > max_coefficient) max_coefficient = coeff_abs;
                if (residual > max_coefficient_residual) max_coefficient_residual = residual;
            }
    *unitarity_defect_out = unitary_defect;
    *coefficient_residual_out = max_coefficient_residual / fmax(1.0, max_coefficient);
    ok = 1;

cleanup:
    free(ao_term_off);
    free(primitive_overlap);
    aim_4c_native_span_free(&native);
    return ok;
}

static int transform_native_perturbation_to_optimized(
    int32_t n_spinors, const double *unitary_re, const double *unitary_im,
    const double *native_re, const double *native_im,
    double *optimized_re, double *optimized_im)
{
    if (n_spinors < 1 || !unitary_re || !unitary_im || !native_re || !native_im ||
        !optimized_re || !optimized_im) return 0;
    const size_t n = (size_t)n_spinors;
    for (size_t p = 0u; p < n; ++p)
        for (size_t q = 0u; q < n; ++q) {
            double re = 0.0, im = 0.0;
            for (size_t a = 0u; a < n; ++a)
                for (size_t b = 0u; b < n; ++b) {
                    const kr_test_complex left = {unitary_re[a * n + p], -unitary_im[a * n + p]};
                    const size_t native_ix = a * n + b;
                    const kr_test_complex perturbation = {native_re[native_ix], native_im[native_ix]};
                    const kr_test_complex right = {unitary_re[b * n + q], unitary_im[b * n + q]};
                    const kr_test_complex transformed = kr_test_complex_mul(
                        kr_test_complex_mul(left, perturbation), right);
                    re += transformed.re;
                    im += transformed.im;
                }
            if (!isfinite(re) || !isfinite(im)) return 0;
            optimized_re[p * n + q] = re;
            optimized_im[p * n + q] = im;
        }
    return 1;
}

static int transform_optimized_perturbation_to_native(
    int32_t n_spinors, const double *unitary_re, const double *unitary_im,
    const double *optimized_re, const double *optimized_im,
    double *native_re, double *native_im)
{
    if (n_spinors < 1 || !unitary_re || !unitary_im || !optimized_re || !optimized_im ||
        !native_re || !native_im) return 0;
    const size_t n = (size_t)n_spinors;
    for (size_t p = 0u; p < n; ++p)
        for (size_t q = 0u; q < n; ++q) {
            double re = 0.0, im = 0.0;
            for (size_t a = 0u; a < n; ++a)
                for (size_t b = 0u; b < n; ++b) {
                    const kr_test_complex left = {unitary_re[p * n + a], unitary_im[p * n + a]};
                    const size_t optimized_ix = a * n + b;
                    const kr_test_complex perturbation = {optimized_re[optimized_ix], optimized_im[optimized_ix]};
                    const kr_test_complex right = {unitary_re[q * n + b], -unitary_im[q * n + b]};
                    const kr_test_complex transformed = kr_test_complex_mul(
                        kr_test_complex_mul(left, perturbation), right);
                    re += transformed.re;
                    im += transformed.im;
                }
            if (!isfinite(re) || !isfinite(im)) return 0;
            native_re[p * n + q] = re;
            native_im[p * n + q] = im;
        }
    return 1;
}

static kr_test_complex kr_test_dot(int32_t n, const double *a_re, const double *a_im,
                                   const double *b_re, const double *b_im)
{
    kr_test_complex sum = {0.0, 0.0};
    for (int32_t i = 0; i < n; ++i) {
        const kr_test_complex a = {a_re[i], -a_im[i]};
        const kr_test_complex b = {b_re[i], b_im[i]};
        const kr_test_complex term = kr_test_complex_mul(a, b);
        sum.re += term.re;
        sum.im += term.im;
    }
    return sum;
}

/* A public four-root H2+ response with two requested zero-weight roots. The
 * perturbation is defined in the returned optimized frame, independently
 * transformed to the fixed native frame expected by the public response API,
 * then checked against the complete one-electron eigenbasis reconstructed
 * from its state-specific RDMs and root certificates. */
static int run_zero_weight_h2plus_response(void)
{
    enum { N_SPINORS = 4, N_ROOTS = 4, N_DETERMINANTS = 4 };
    const double z[2] = {1.0, 1.0};
    const double xyz[6] = {0.0, 0.0, -0.7, 0.0, 0.0, 0.7};
    const int32_t pair_space[2] = {0, 0};
    const aim_kr_gasscf_spec spec = {
        .operator_kind = AIM_KR_GASSCF_DC, .n_electrons = 1, .n_kramers_pairs = 2,
        .pair_space = pair_space, .n_gas = 1, .gas_norb = {2}, .cum_min = {1}, .cum_max = {1},
        .basis_name = "sto-3g", .c_light = AIM_C_AU, .max_determinants = N_DETERMINANTS
    };
    aim_gasscf_state_request requests[N_ROOTS] = {{0}};
    for (int32_t root = 0; root < N_ROOTS; ++root) {
        requests[root].has_state_id = 1;
        requests[root].state_id = 301 + root;
        requests[root].irrep_component = -1;
        requests[root].ordinal_kind = AIM_GASSCF_ORDINAL_SECTOR_LOCAL;
        requests[root].ordinal = root;
        requests[root].ordinal_index_base = 0;
        requests[root].raw_weight = root < 2 ? 1.0 : 0.0;
        requests[root].selected = root == 2;
    }
    aim_gasscf_ensemble_spec *states = NULL;
    aim_kr_gasscf_result *result = NULL;
    aim_kr_gasscf_report report;
    aim_kr_gasscf_certificate certificate;
    uint64_t *determinants = NULL;
    int32_t status = AIM_ERR_ARG, n_determinants = 0;
    int ok = 0;
    memset(&report, 0, sizeof(report));

    if (aim_gasscf_ensemble_spec_create(NULL, N_ROOTS, requests, NULL, &states) != AIM_OK) {
        fprintf(stderr, "KR zero-weight response: create four-root request\n");
        goto cleanup;
    }
    result = aim_kr_gasscf_from_geometry(NULL, 2, z, xyz, &spec, states, &report);
    if (!result || report.ensemble.status != AIM_OK || !report.ensemble.converged ||
        report.ensemble.n_states != N_ROOTS || report.n_determinants != N_DETERMINANTS ||
        aim_kr_gasscf_result_certificate(result, &certificate) != AIM_OK ||
        certificate.n_spinors != N_SPINORS || certificate.n_primitives < 1) {
        fprintf(stderr, "KR zero-weight response: public H2+ solve failed (%d, %s)\n",
                report.ensemble.status, report.detail);
        goto cleanup;
    }

    const size_t nprim = (size_t)certificate.n_primitives;
    if (nprim > SIZE_MAX / 4u / N_SPINORS) {
        fprintf(stderr, "KR zero-weight response: primitive coefficient size overflows\n");
        goto cleanup;
    }
    const size_t ncoeff = nprim * 4u * N_SPINORS;
    aim_kr_spinor_primitive *primitive = (aim_kr_spinor_primitive *)calloc(nprim, sizeof(*primitive));
    double *basis_re = (double *)calloc(ncoeff, sizeof(*basis_re));
    double *basis_im = (double *)calloc(ncoeff, sizeof(*basis_im));
    double basis_z[2], basis_zeta[2], basis_xyz[6];
    double unitary_re[N_SPINORS * N_SPINORS], unitary_im[N_SPINORS * N_SPINORS];
    int32_t spinor_partner[N_SPINORS], pair_first[2], pair_second[2];
    double spinor_phase_re[N_SPINORS], spinor_phase_im[N_SPINORS];
    double unitary_defect = INFINITY, coefficient_residual = INFINITY;
    if (!primitive || !basis_re || !basis_im ||
        aim_kr_gasscf_result_copy_spinor_basis(result, 2u, basis_z, basis_zeta, basis_xyz,
                                               nprim, primitive, ncoeff, basis_re, basis_im,
                                               N_SPINORS, spinor_partner, spinor_phase_re,
                                               spinor_phase_im) != AIM_OK ||
        !recover_native_to_optimized_unitary(
            2, z, xyz, "sto-3g", nprim, primitive, basis_re, basis_im, N_SPINORS,
            spinor_partner, spinor_phase_re, spinor_phase_im, unitary_re, unitary_im,
            &unitary_defect, &coefficient_residual) ||
        unitary_defect >= 1e-8 || coefficient_residual >= 1e-8) {
        fprintf(stderr, "KR zero-weight response: independent native/optimized frame proof failed "
                        "(U defect %.3g, coefficient residual %.3g)\n",
                unitary_defect, coefficient_residual);
        free(primitive); free(basis_re); free(basis_im);
        goto cleanup;
    }
    for (size_t atom = 0u; atom < 2u; ++atom)
        if (basis_z[atom] != z[atom] || basis_zeta[atom] != 0.0 ||
            fabs(basis_xyz[3u * atom] - xyz[3u * atom]) > 1e-14 ||
            fabs(basis_xyz[3u * atom + 1u] - xyz[3u * atom + 1u]) > 1e-14 ||
            fabs(basis_xyz[3u * atom + 2u] - xyz[3u * atom + 2u]) > 1e-14) {
            fprintf(stderr, "KR zero-weight response: returned point-nucleus H2+ geometry changed\n");
            free(primitive); free(basis_re); free(basis_im);
            goto cleanup;
        }
    int32_t n_pairs = 0;
    for (int32_t p = 0; p < N_SPINORS; ++p) {
        if (spinor_partner[p] > p && n_pairs < 2) {
            pair_first[n_pairs] = p;
            pair_second[n_pairs] = spinor_partner[p];
            ++n_pairs;
        }
    }
    if (n_pairs != 2 || pair_first[0] != 0 || pair_first[1] != 2 ||
        aim_gasscf_kr_gas_enumerate(2, 1, 1, pair_first, pair_second, pair_space,
                                     (int32_t[1]){2}, (int32_t[1]){1}, (int32_t[1]){1},
                                     N_DETERMINANTS, &determinants, &n_determinants) != AIM_OK ||
        n_determinants != N_DETERMINANTS) {
        fprintf(stderr, "KR zero-weight response: exact one-electron determinant basis is incomplete\n");
        free(primitive); free(basis_re); free(basis_im);
        goto cleanup;
    }

    double dhopt_re[N_SPINORS * N_SPINORS] = {0.0}, dhopt_im[N_SPINORS * N_SPINORS] = {0.0};
    double dhnative_re[N_SPINORS * N_SPINORS], dhnative_im[N_SPINORS * N_SPINORS];
    const double coupling = 0.125;
    add_time_even_pair_hopping(N_SPINORS, pair_first[0], pair_first[1], spinor_partner,
                               spinor_phase_re, spinor_phase_im, coupling, dhopt_re, dhopt_im);
    double t_even_defect = 0.0, hermitian_defect = 0.0;
    for (int32_t p = 0; p < N_SPINORS; ++p)
        for (int32_t q = 0; q < N_SPINORS; ++q) {
            const size_t pq = (size_t)p * N_SPINORS + (size_t)q;
            const size_t qp = (size_t)q * N_SPINORS + (size_t)p;
            const size_t barpq = (size_t)spinor_partner[p] * N_SPINORS + (size_t)spinor_partner[q];
            const double fr = spinor_phase_re[p] * spinor_phase_re[q] +
                              spinor_phase_im[p] * spinor_phase_im[q];
            const double fi = spinor_phase_im[p] * spinor_phase_re[q] -
                              spinor_phase_re[p] * spinor_phase_im[q];
            const double want_re = fr * dhopt_re[pq] + fi * dhopt_im[pq];
            const double want_im = fi * dhopt_re[pq] - fr * dhopt_im[pq];
            const double tr_defect = hypot(dhopt_re[barpq] - want_re, dhopt_im[barpq] - want_im);
            const double h_defect = hypot(dhopt_re[pq] - dhopt_re[qp],
                                          dhopt_im[pq] + dhopt_im[qp]);
            if (tr_defect > t_even_defect) t_even_defect = tr_defect;
            if (h_defect > hermitian_defect) hermitian_defect = h_defect;
        }
    if (t_even_defect > 1e-12 || hermitian_defect > 1e-12) {
        fprintf(stderr, "KR zero-weight response: constructed perturbation is not Hermitian/T-even "
                        "(defects %.3g/%.3g)\n", hermitian_defect, t_even_defect);
        free(primitive); free(basis_re); free(basis_im);
        goto cleanup;
    }
    if (!transform_optimized_perturbation_to_native(N_SPINORS, unitary_re, unitary_im,
                                                     dhopt_re, dhopt_im,
                                                     dhnative_re, dhnative_im)) {
        fprintf(stderr, "KR zero-weight response: transform the T-even operator into native coordinates\n");
        free(primitive); free(basis_re); free(basis_im);
        goto cleanup;
    }
    double native_t_even_defect = 0.0, native_hermitian_defect = 0.0;
    for (int32_t p = 0; p < N_SPINORS; ++p)
        for (int32_t q = 0; q < N_SPINORS; ++q) {
            const size_t pq = (size_t)p * N_SPINORS + (size_t)q;
            const size_t qp = (size_t)q * N_SPINORS + (size_t)p;
            const size_t barpq = (size_t)spinor_partner[p] * N_SPINORS +
                                 (size_t)spinor_partner[q];
            const double fr = spinor_phase_re[p] * spinor_phase_re[q] +
                              spinor_phase_im[p] * spinor_phase_im[q];
            const double fi = spinor_phase_im[p] * spinor_phase_re[q] -
                              spinor_phase_re[p] * spinor_phase_im[q];
            const double want_re = fr * dhnative_re[pq] + fi * dhnative_im[pq];
            const double want_im = fi * dhnative_re[pq] - fr * dhnative_im[pq];
            const double defect = hypot(dhnative_re[barpq] - want_re,
                                        dhnative_im[barpq] - want_im);
            const double hermitian = hypot(dhnative_re[pq] - dhnative_re[qp],
                                           dhnative_im[pq] + dhnative_im[qp]);
            if (defect > native_t_even_defect) native_t_even_defect = defect;
            if (hermitian > native_hermitian_defect) native_hermitian_defect = hermitian;
        }
    if (native_t_even_defect > 1e-8 || native_hermitian_defect > 1e-8) {
        fprintf(stderr, "KR zero-weight response: native-frame operator is not Hermitian/T-even "
                        "(defects %.3g/%.3g)\n", native_hermitian_defect, native_t_even_defect);
        free(primitive); free(basis_re); free(basis_im);
        goto cleanup;
    }

    double ci_re[N_ROOTS][N_DETERMINANTS], ci_im[N_ROOTS][N_DETERMINANTS];
    double root_energy[N_ROOTS];
    double root_derivative_rdm[N_ROOTS];
    int32_t root_partner[N_ROOTS];
    double root_phase_re[N_ROOTS], root_phase_im[N_ROOTS];
    const aim_rdm_archive *archive = aim_kr_gasscf_result_rdm_archive(result);
    if (!archive || aim_rdm_archive_state_count(archive) != N_ROOTS ||
        aim_kr_gasscf_result_copy_state_time_reverse_map(result, N_ROOTS, root_partner,
                                                         root_phase_re, root_phase_im) != AIM_OK) {
        fprintf(stderr, "KR zero-weight response: recover root identity and state RDMs\n");
        free(primitive); free(basis_re); free(basis_im);
        goto cleanup;
    }
    for (int32_t root = 0; root < N_ROOTS; ++root) {
        aim_gasscf_ensemble_state_info info;
        aim_kr_gasscf_root_certificate root_cert;
        aim_rdm_record record;
        if (aim_kr_gasscf_result_state_info(result, (size_t)root, &info) != AIM_OK ||
            aim_kr_gasscf_result_root_certificate(result, (size_t)root, &root_cert) != AIM_OK ||
            aim_rdm_archive_record_info(archive, 2u * (size_t)root, &record) != AIM_OK ||
            info.state_id != 301 + root || !info.solved || !info.converged ||
            info.selected != (root == 2) ||
            info.raw_weight != (root < 2 ? 1.0 : 0.0) ||
            info.normalized_weight != (root < 2 ? 0.5 : 0.0) ||
            !root_cert.has_resolved_sector_ordinal || root_cert.resolved_sector_ordinal != root ||
            root_cert.eigen_residual_norm_hartree >= 1e-8 || record.rank != 1u || !record.trace_verified ||
            !record.has_expected_trace || fabs(record.expected_trace_real - 1.0) > 1e-12 ||
            fabs(record.trace_real - 1.0) > 1e-8 || fabs(record.trace_imag) > 1e-10 ||
            record.value_count != N_SPINORS * N_SPINORS || !record.real_values || !record.imag_values) {
            fprintf(stderr, "KR zero-weight response: root %d lacks exact identity/RDM provenance\n", root);
            free(primitive); free(basis_re); free(basis_im);
            goto cleanup;
        }
        root_energy[root] = root_cert.eigenvalue_hartree;
        int32_t pivot = 0;
        double pivot_value = -1.0;
        for (int32_t p = 0; p < N_SPINORS; ++p) {
            const size_t diagonal = (size_t)p * N_SPINORS + (size_t)p;
            if (record.real_values[diagonal] > pivot_value) {
                pivot_value = record.real_values[diagonal];
                pivot = p;
            }
        }
        if (!(pivot_value > 1e-8) || fabs(record.imag_values[(size_t)pivot * N_SPINORS + (size_t)pivot]) > 1e-10) {
            fprintf(stderr, "KR zero-weight response: root %d is not a normalized one-electron projector\n", root);
            free(primitive); free(basis_re); free(basis_im);
            goto cleanup;
        }
        const double pivot_amplitude = sqrt(pivot_value);
        for (int32_t p = 0; p < N_SPINORS; ++p) {
            ci_re[root][p] = record.real_values[(size_t)pivot * N_SPINORS + (size_t)p] / pivot_amplitude;
            ci_im[root][p] = record.imag_values[(size_t)pivot * N_SPINORS + (size_t)p] / pivot_amplitude;
        }
        for (int32_t p = 0; p < N_SPINORS; ++p)
            for (int32_t q = 0; q < N_SPINORS; ++q) {
                const size_t ix = (size_t)p * N_SPINORS + (size_t)q;
                const double rr = ci_re[root][p] * ci_re[root][q] + ci_im[root][p] * ci_im[root][q];
                const double ri = ci_re[root][p] * ci_im[root][q] - ci_im[root][p] * ci_re[root][q];
                if (hypot(rr - record.real_values[ix], ri - record.imag_values[ix]) > 1e-8) {
                    fprintf(stderr, "KR zero-weight response: state RDM is not rank-one at root %d\n", root);
                    free(primitive); free(basis_re); free(basis_im);
                    goto cleanup;
                }
            }
        root_derivative_rdm[root] = 0.0;
        for (int32_t p = 0; p < N_SPINORS; ++p)
            for (int32_t q = 0; q < N_SPINORS; ++q) {
                const size_t ix = (size_t)p * N_SPINORS + (size_t)q;
                root_derivative_rdm[root] += dhopt_re[ix] * record.real_values[ix] -
                                             dhopt_im[ix] * record.imag_values[ix];
            }
    }
    for (int32_t root = 0; root < N_ROOTS; ++root)
        for (int32_t other = 0; other < N_ROOTS; ++other) {
            const kr_test_complex overlap = kr_test_dot(N_SPINORS,
                ci_re[root], ci_im[root], ci_re[other], ci_im[other]);
            const double target = root == other ? 1.0 : 0.0;
            if (hypot(overlap.re - target, overlap.im) > 1e-8) {
                fprintf(stderr, "KR zero-weight response: state RDM roots are not orthonormal\n");
                free(primitive); free(basis_re); free(basis_im);
                goto cleanup;
            }
        }
    if (root_partner[0] != 1 || root_partner[1] != 0 ||
        root_partner[2] != 3 || root_partner[3] != 2 ||
        fabs(root_energy[0] - root_energy[1]) > 1e-8 ||
        fabs(root_energy[2] - root_energy[3]) > 1e-8 ||
        fabs(root_energy[2] - root_energy[0]) < 1e-8) {
        fprintf(stderr, "KR zero-weight response: the complete g/u Kramers root pairs were not retained\n");
        free(primitive); free(basis_re); free(basis_im);
        goto cleanup;
    }

    double orbital_re[N_SPINORS * N_SPINORS], orbital_im[N_SPINORS * N_SPINORS];
    double response_re[N_DETERMINANTS * N_ROOTS], response_im[N_DETERMINANTS * N_ROOTS];
    aim_kr_gasscf_response_report response;
    status = aim_kr_gasscf_result_operator_response(
        result, dhnative_re, dhnative_im, (double[N_SPINORS * N_SPINORS * N_SPINORS * N_SPINORS]){0.0},
        (double[N_SPINORS * N_SPINORS * N_SPINORS * N_SPINORS]){0.0}, 1e-9,
        N_SPINORS * N_SPINORS, orbital_re, orbital_im, N_DETERMINANTS * N_ROOTS,
        response_re, response_im, &response);
    if (status != AIM_OK || response.status != AIM_OK || response.n_zero_weight_cp_roots != 2 ||
        response.n_orbital_coordinates != 0 || response.n_ci_tangents != 4 ||
        response.full_double_group_preserved != 0 ||
        response.orbital_generator_count != N_SPINORS * N_SPINORS ||
        response.ci_coefficient_count != N_DETERMINANTS * N_ROOTS ||
        !(response.gradient_rhs_norm > 1e-10) || response.linear_residual_norm >= 1e-8 ||
        response.zero_root_linear_response_residual_norm >= 1e-8) {
        fprintf(stderr, "KR zero-weight response: public CP solve/report mismatch (%d, %s; roots %d, "
                        "tangents %d, residual %.3g/%.3g)\n", status, response.detail,
                response.n_zero_weight_cp_roots, response.n_ci_tangents,
                response.linear_residual_norm, response.zero_root_linear_response_residual_norm);
        free(primitive); free(basis_re); free(basis_im);
        goto cleanup;
    }
    for (size_t ix = 0u; ix < N_SPINORS * N_SPINORS; ++ix)
        if (hypot(orbital_re[ix], orbital_im[ix]) > 1e-10) {
            fprintf(stderr, "KR zero-weight response: one-electron full-CI response has a spurious orbital step\n");
            free(primitive); free(basis_re); free(basis_im);
            goto cleanup;
        }

    double max_cp_equation_residual = 0.0, max_zero_root_cp_residual = 0.0;
    double max_response_reference_error = 0.0, max_time_reversal_defect = 0.0;
    double weighted_derivative = 0.0;
    for (int32_t root = 0; root < N_ROOTS; ++root) {
        double expected_re[N_SPINORS] = {0.0}, expected_im[N_SPINORS] = {0.0};
        /* The exact one-electron determinant list is a permutation of spinor
         * basis vectors; map it explicitly before checking the public result. */
        double cdet_re[N_DETERMINANTS], cdet_im[N_DETERMINANTS];
        double actual_re[N_DETERMINANTS], actual_im[N_DETERMINANTS];
        for (int32_t det = 0; det < N_DETERMINANTS; ++det) {
            int32_t spinor = -1;
            for (int32_t p = 0; p < N_SPINORS; ++p)
                if (determinants[det] == (UINT64_C(1) << p)) spinor = p;
            if (spinor < 0) {
                fprintf(stderr, "KR zero-weight response: determinant is not a one-electron spinor\n");
                free(primitive); free(basis_re); free(basis_im);
                goto cleanup;
            }
            cdet_re[det] = ci_re[root][spinor];
            cdet_im[det] = ci_im[root][spinor];
            actual_re[det] = response_re[(size_t)det * N_ROOTS + (size_t)root];
            actual_im[det] = response_im[(size_t)det * N_ROOTS + (size_t)root];
        }
        double derivative_re = 0.0, derivative_im = 0.0;
        for (int32_t p = 0; p < N_SPINORS; ++p)
            for (int32_t q = 0; q < N_SPINORS; ++q) {
                const kr_test_complex left = {ci_re[root][p], -ci_im[root][p]};
                const kr_test_complex h = {dhopt_re[(size_t)p * N_SPINORS + (size_t)q],
                                           dhopt_im[(size_t)p * N_SPINORS + (size_t)q]};
                const kr_test_complex right = {ci_re[root][q], ci_im[root][q]};
                const kr_test_complex value = kr_test_complex_mul(kr_test_complex_mul(left, h), right);
                derivative_re += value.re;
                derivative_im += value.im;
            }
        if (fabs(derivative_re - root_derivative_rdm[root]) > 1e-8) {
            fprintf(stderr, "KR zero-weight response: RDM and orbital-vector energy derivatives differ at root %d\n",
                    root);
            free(primitive); free(basis_re); free(basis_im);
            goto cleanup;
        }
        if (root < 2) weighted_derivative += 0.5 * derivative_re;
        if (fabs(derivative_im) > 1e-9) {
            fprintf(stderr, "KR zero-weight response: complex state energy derivative at root %d\n", root);
            free(primitive); free(basis_re); free(basis_im);
            goto cleanup;
        }

        for (int32_t other = 0; other < N_ROOTS; ++other) {
            if (other == root) continue;
            double v_re = 0.0, v_im = 0.0;
            for (int32_t p = 0; p < N_SPINORS; ++p)
                for (int32_t q = 0; q < N_SPINORS; ++q) {
                    const kr_test_complex left = {ci_re[other][p], -ci_im[other][p]};
                    const size_t ix = (size_t)p * N_SPINORS + (size_t)q;
                    const kr_test_complex h = {dhopt_re[ix], dhopt_im[ix]};
                    const kr_test_complex right = {ci_re[root][q], ci_im[root][q]};
                    const kr_test_complex value = kr_test_complex_mul(kr_test_complex_mul(left, h), right);
                    v_re += value.re;
                    v_im += value.im;
                }
            const double gap = root_energy[root] - root_energy[other];
            if (fabs(gap) <= 1e-8) {
                if (hypot(v_re, v_im) > 1e-8) {
                    fprintf(stderr, "KR zero-weight response: unresolved coupling inside a degenerate root block\n");
                    free(primitive); free(basis_re); free(basis_im);
                    goto cleanup;
                }
                continue;
            }
            const double coefficient_re = v_re / gap;
            const double coefficient_im = v_im / gap;
            for (int32_t p = 0; p < N_SPINORS; ++p) {
                expected_re[p] += ci_re[other][p] * coefficient_re - ci_im[other][p] * coefficient_im;
                expected_im[p] += ci_re[other][p] * coefficient_im + ci_im[other][p] * coefficient_re;
            }
        }
        double expected_det_re[N_DETERMINANTS], expected_det_im[N_DETERMINANTS];
        for (int32_t det = 0; det < N_DETERMINANTS; ++det) {
            int32_t spinor = -1;
            for (int32_t p = 0; p < N_SPINORS; ++p)
                if (determinants[det] == (UINT64_C(1) << p)) spinor = p;
            expected_det_re[det] = expected_re[spinor];
            expected_det_im[det] = expected_im[spinor];
        }
        const kr_test_complex phase_overlap = kr_test_dot(N_DETERMINANTS,
            expected_det_re, expected_det_im, actual_re, actual_im);
        const double phase_norm = hypot(phase_overlap.re, phase_overlap.im);
        double expected_norm2 = 0.0, response_difference2 = 0.0;
        if (!(phase_norm > 1e-8)) {
            fprintf(stderr, "KR zero-weight response: root %d has no independent nonzero CP response\n", root);
            free(primitive); free(basis_re); free(basis_im);
            goto cleanup;
        }
        const double phase_re = phase_overlap.re / phase_norm;
        const double phase_im = phase_overlap.im / phase_norm;
        double actual_spinor_re[N_SPINORS] = {0.0}, actual_spinor_im[N_SPINORS] = {0.0};
        for (int32_t det = 0; det < N_DETERMINANTS; ++det) {
            int32_t spinor = -1;
            for (int32_t p = 0; p < N_SPINORS; ++p)
                if (determinants[det] == (UINT64_C(1) << p)) spinor = p;
            actual_spinor_re[spinor] = actual_re[det];
            actual_spinor_im[spinor] = actual_im[det];
        }
        for (int32_t other = 0; other < N_ROOTS; ++other) {
            kr_test_complex projected = {0.0, 0.0};
            for (int32_t p = 0; p < N_SPINORS; ++p) {
                const kr_test_complex left = {ci_re[other][p], -ci_im[other][p]};
                const kr_test_complex right = {actual_spinor_re[p], actual_spinor_im[p]};
                const kr_test_complex term = kr_test_complex_mul(left, right);
                projected.re += term.re;
                projected.im += term.im;
            }
            double v_re = 0.0, v_im = 0.0;
            for (int32_t p = 0; p < N_SPINORS; ++p)
                for (int32_t q = 0; q < N_SPINORS; ++q) {
                    const kr_test_complex left = {ci_re[other][p], -ci_im[other][p]};
                    const size_t ix = (size_t)p * N_SPINORS + (size_t)q;
                    const kr_test_complex h = {dhopt_re[ix], dhopt_im[ix]};
                    const kr_test_complex right = {
                        ci_re[root][q] * phase_re - ci_im[root][q] * phase_im,
                        ci_re[root][q] * phase_im + ci_im[root][q] * phase_re
                    };
                    const kr_test_complex value = kr_test_complex_mul(kr_test_complex_mul(left, h), right);
                    v_re += value.re;
                    v_im += value.im;
                }
            const double spectral_re = (root_energy[other] - root_energy[root]) * projected.re +
                                       v_re - (other == root ? derivative_re * phase_re -
                                                                  derivative_im * phase_im : 0.0);
            const double spectral_im = (root_energy[other] - root_energy[root]) * projected.im +
                                       v_im - (other == root ? derivative_re * phase_im +
                                                                  derivative_im * phase_re : 0.0);
            const double residual = hypot(spectral_re, spectral_im);
            if (residual > max_cp_equation_residual) max_cp_equation_residual = residual;
            if (root >= 2 && residual > max_zero_root_cp_residual)
                max_zero_root_cp_residual = residual;
        }
        for (int32_t det = 0; det < N_DETERMINANTS; ++det) {
            const double ex_re = expected_det_re[det] * phase_re - expected_det_im[det] * phase_im;
            const double ex_im = expected_det_re[det] * phase_im + expected_det_im[det] * phase_re;
            const double delta = hypot(actual_re[det] - ex_re, actual_im[det] - ex_im);
            response_difference2 += delta * delta;
            expected_norm2 += ex_re * ex_re + ex_im * ex_im;
        }
        const double response_error = sqrt(response_difference2) / fmax(1.0, sqrt(expected_norm2));
        if (response_error > max_response_reference_error) max_response_reference_error = response_error;
    }
    if (max_cp_equation_residual > 1e-8 || max_zero_root_cp_residual > 1e-8 ||
        max_response_reference_error > 1e-8 ||
        fabs(weighted_derivative - response.electronic_energy_derivative_hartree) > 1e-8 ||
        fabs(weighted_derivative) > 1e-8) {
        fprintf(stderr, "KR zero-weight response: independent exact 1e check failed "
                        "(CP %.3g, zero-root CP %.3g, reference %.3g, dE %.3g)\n",
                max_cp_equation_residual, max_zero_root_cp_residual, max_response_reference_error,
                weighted_derivative - response.electronic_energy_derivative_hartree);
        free(primitive); free(basis_re); free(basis_im);
        goto cleanup;
    }
    for (int32_t root = 0; root < N_ROOTS; ++root) {
        const int32_t partner_root = root_partner[root];
        if (partner_root < 0 || partner_root >= N_ROOTS || root_partner[partner_root] != root ||
            fabs(hypot(root_phase_re[root], root_phase_im[root]) - 1.0) > 1e-8) {
            fprintf(stderr, "KR zero-weight response: invalid public root time-reversal map\n");
            free(primitive); free(basis_re); free(basis_im);
            goto cleanup;
        }
        for (int32_t det = 0; det < N_DETERMINANTS; ++det) {
            int32_t spinor = -1;
            for (int32_t p = 0; p < N_SPINORS; ++p)
                if (determinants[det] == (UINT64_C(1) << p)) spinor = p;
            if (spinor < 0) {
                fprintf(stderr, "KR zero-weight response: malformed one-electron determinant in T check\n");
                free(primitive); free(basis_re); free(basis_im);
                goto cleanup;
            }
            const int32_t partner_det = spinor_partner[spinor];
            int32_t partner_row = -1;
            for (int32_t row = 0; row < N_DETERMINANTS; ++row)
                if (determinants[row] == (UINT64_C(1) << partner_det)) partner_row = row;
            if (partner_row < 0) {
                fprintf(stderr, "KR zero-weight response: time-reversed determinant is absent\n");
                free(primitive); free(basis_re); free(basis_im);
                goto cleanup;
            }
            const int32_t source = partner_row * N_ROOTS + root;
            const int32_t target = det * N_ROOTS + partner_root;
            const double phase_d_re = spinor_phase_re[partner_det];
            const double phase_d_im = spinor_phase_im[partner_det];
            const double tr_re = phase_d_re * response_re[source] + phase_d_im * response_im[source];
            const double tr_im = phase_d_im * response_re[source] - phase_d_re * response_im[source];
            const double want_re = root_phase_re[root] * response_re[target] - root_phase_im[root] * response_im[target];
            const double want_im = root_phase_re[root] * response_im[target] + root_phase_im[root] * response_re[target];
            const double defect = hypot(tr_re - want_re, tr_im - want_im);
            if (defect > max_time_reversal_defect) max_time_reversal_defect = defect;
        }
    }
    free(primitive); free(basis_re); free(basis_im);
    if (max_time_reversal_defect > 1e-8) {
        fprintf(stderr, "KR zero-weight response: CP roots violate the exact T map (%.3g)\n",
                max_time_reversal_defect);
        goto cleanup;
    }
    printf("KR_ZERO_WEIGHT_RESPONSE system=H2+ roots=%d zero_weight=%d U_defect=%.3g "
           "coefficient_residual=%.3g CP_residual=%.3g zero_root_CP=%.3g "
           "reference_error=%.3g T_defect=%.3g dE=%.12g\n",
           N_ROOTS, response.n_zero_weight_cp_roots, unitary_defect, coefficient_residual,
           max_cp_equation_residual, max_zero_root_cp_residual, max_response_reference_error,
           max_time_reversal_defect, response.electronic_energy_derivative_hartree);
    ok = 1;

cleanup:
    free(determinants);
    aim_kr_gasscf_result_destroy(result);
    aim_gasscf_ensemble_spec_destroy(states);
    return ok;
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
    double unitary_re[N_SPINORS * N_SPINORS], unitary_im[N_SPINORS * N_SPINORS];
    double dh_optimized_re[N_SPINORS * N_SPINORS], dh_optimized_im[N_SPINORS * N_SPINORS];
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
    double unitary_defect = INFINITY, coefficient_residual = INFINITY;
    CHECK(recover_native_to_optimized_unitary(
              N_ATOMS, z, xyz, "sto-3g", (size_t)certificate.n_primitives, primitive,
              basis_re, basis_im, N_SPINORS, partner, phase_re, phase_im,
              unitary_re, unitary_im, &unitary_defect, &coefficient_residual) &&
          unitary_defect < 1e-8 && coefficient_residual < 1e-8,
          "independent RKB metric overlap recovers a unitary native-to-optimized frame "
          "(U defect %.3g, coefficient residual %.3g)", unitary_defect, coefficient_residual);
    CHECK(transform_native_perturbation_to_optimized(
              N_SPINORS, unitary_re, unitary_im, dh_re, dh_im,
              dh_optimized_re, dh_optimized_im),
          "transform the unchanged native-basis perturbation with independently recovered U");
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
    double orbital_norm2 = 0.0, ci_norm2 = 0.0, ensemble_derivative = 0.0, archive_derivative = 0.0;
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
        ensemble_derivative += dh_optimized_re[ix] * gamma1_re[ix] - dh_optimized_im[ix] * gamma1_im[ix];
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
                (dh_optimized_re[ix] * record.real_values[ix] - dh_optimized_im[ix] * record.imag_values[ix]);
    }
    CHECK(fabs(ensemble_derivative) > 1e-6 &&
          close_scaled(archive_derivative, ensemble_derivative, 1e-10, 1e-10) &&
          close_scaled(response.electronic_energy_derivative_hartree, archive_derivative, 1e-8, 1e-8),
          "response derivative %.15g matches optimized-basis state-RDM contraction %.15g and ensemble contraction %.15g",
          response.electronic_energy_derivative_hartree, archive_derivative, ensemble_derivative);
    printf("KR_SPLIT_RESPONSE system=H4(2+) group=%s determinants=%d roots=%d weights=0.5,0.125x4 sum=%.9g "
           "root0_gap=%.9g "
           "orbital_tangents=%d ci_tangents=%d zero_weight_cp=%d orbital_norm=%.9g ci_norm=%.9g "
           "U_defect=%.3g coefficient_residual=%.3g "
           "dE_response=%.15g dE_state_RDM=%.15g dE_ensemble_RDM=%.15g "
           "E_direct=%.15g Tr_Gamma1=%.9g Tr_Gamma2=%.9g\n",
           report.spatial_group, (int)report.n_determinants, N_STATES, weight_sum, root0_gap,
           (int)response.n_orbital_coordinates, (int)response.n_ci_tangents,
           (int)response.n_zero_weight_cp_roots, sqrt(orbital_norm2), sqrt(ci_norm2),
           unitary_defect, coefficient_residual,
           response.electronic_energy_derivative_hartree, archive_derivative, ensemble_derivative,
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
    if (!run_split_gas_joint_response() || !run_zero_weight_h2plus_response()) return 1;
    puts("PASS: KR pair contractions for He/H2 and split-GAS/H2+ zero-weight analytic response");
    return 0;
}
