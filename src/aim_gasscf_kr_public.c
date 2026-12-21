/*
 * aim_gasscf_kr_public.c — Public native KR-SA-GASSCF result and RDM catalog
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"
#include "aim_4c_internal.h"
#include "aim/kr_gasscf.h"

enum { AIM_KR_PUBLIC_MAX_SPINORS = 32, AIM_KR_PUBLIC_MAX_DETERMINANTS = 128 };
#define AIM_KR_PUBLIC_RDM_BUDGET_BYTES ((size_t)512u * 1024u * 1024u)

struct aim_kr_gasscf_result {
    aim_gasscf_ensemble_spec *states;
    aim_kr_gasscf_report report;
    aim_kr_gasscf_certificate certificate;
    aim_4c_native_span native;
    aim_4c_spinor_integrals integrals;
    int32_t n_determinants;
    int32_t n_electrons;
    int32_t n_gas;
    double numerical_tolerance;
    double degeneracy_tolerance;
    double residual_tolerance;
    int32_t has_root_spectrum_certificate;
    int32_t has_root_cutoff_gap;
    double root_cutoff_gap_hartree;
    uint64_t *determinants;
    int32_t *pair_space;
    double *orbital_unitary_re;
    double *orbital_unitary_im;
    double *ci_re;
    double *ci_im;
    int32_t *root_time_reverse_partner;
    double *root_time_reverse_phase_re;
    double *root_time_reverse_phase_im;
    double *root_eigenvalue_hartree;
    double *root_eigen_residual_hartree;
    double *root_follow_overlap;
    double *state_electronic_energy;
    double *state_total_energy;
    double *ensemble_rdm1_re;
    double *ensemble_rdm1_im;
    double *ensemble_rdm2_re;
    double *ensemble_rdm2_im;
    aim_rdm_archive *rdm_archive;
};

typedef struct aim_kr_gasscf_corep_entry {
    char double_group[32];
    char fingerprint[AIM_SYM_REP_FINGERPRINT_CAP];
    char corepresentation[AIM_SYM_REP_IDENTITY_CAP];
    int32_t real_irrep_dimension;
    int32_t schur_dimension;
    int32_t central_character;
    int32_t time_reversal_square;
    int32_t state_count;
} aim_kr_gasscf_corep_entry;

struct aim_kr_gasscf_symmetry_catalog {
    int32_t operation_count;
    size_t n_corepresentations;
    aim_kr_gasscf_corep_entry *corepresentation;
};

static size_t aim_kr_public_i2(size_t n, size_t p, size_t q)
{
    return p * n + q;
}

static size_t aim_kr_public_i4(size_t n, size_t p, size_t r, size_t q, size_t s)
{
    return ((p * n + r) * n + q) * n + s;
}

static void aim_kr_public_zadd(double ar, double ai, double br, double bi, double *sr, double *si)
{
    *sr += ar * br - ai * bi;
    *si += ar * bi + ai * br;
}

static double aim_kr_public_max_abs(size_t count, const double *re, const double *im)
{
    double maximum = 0.0;
    for (size_t ix = 0u; ix < count; ++ix) {
        const double value = hypot(re[ix], im[ix]);
        if (value > maximum) maximum = value;
    }
    return maximum;
}

static int32_t aim_kr_public_group_ci_tangent_validate(
    int32_t dimension,
    int32_t n_states,
    int32_t n_elements,
    const double *determinant_action_re,
    const double *determinant_action_im,
    const double *root_representation_re,
    const double *root_representation_im,
    const double *tangent_re,
    const double *tangent_im,
    double tolerance)
{
    if (dimension < 1 || n_states < 1 || n_elements < 1 || !determinant_action_re ||
        !determinant_action_im || !root_representation_re || !root_representation_im ||
        !tangent_re || !tangent_im || !isfinite(tolerance) || !(tolerance > 0.0)) return AIM_ERR_ARG;
    const size_t nd = (size_t)dimension, nr = (size_t)n_states, nvec = nd * nr;
    if (nd > SIZE_MAX / nr / sizeof(double)) return AIM_ERR_RANGE;
    double *temporary_re = (double *)malloc(nvec * sizeof(double));
    double *temporary_im = (double *)malloc(nvec * sizeof(double));
    if (!temporary_re || !temporary_im) { free(temporary_re); free(temporary_im); return AIM_ERR_NOMEM; }
    double defect2 = 0.0;
    for (int32_t element = 0; element < n_elements; ++element) {
        const size_t doff = (size_t)element * nd * nd;
        const size_t roff = (size_t)element * nr * nr;
        for (int32_t row = 0; row < dimension; ++row)
            for (int32_t root = 0; root < n_states; ++root) {
                double rr = 0.0, ri = 0.0;
                for (int32_t k = 0; k < dimension; ++k) {
                    const size_t dix = doff + (size_t)k * nd + (size_t)row;
                    const size_t tix = (size_t)k * nr + (size_t)root;
                    aim_kr_public_zadd(determinant_action_re[dix], -determinant_action_im[dix],
                                       tangent_re[tix], tangent_im[tix], &rr, &ri);
                }
                temporary_re[(size_t)row * nr + (size_t)root] = rr;
                temporary_im[(size_t)row * nr + (size_t)root] = ri;
            }
        for (int32_t row = 0; row < dimension; ++row)
            for (int32_t root = 0; root < n_states; ++root) {
                double rr = 0.0, ri = 0.0;
                for (int32_t k = 0; k < n_states; ++k) {
                    const size_t a = (size_t)row * nr + (size_t)k;
                    const size_t b = roff + (size_t)k * nr + (size_t)root;
                    aim_kr_public_zadd(temporary_re[a], temporary_im[a],
                                       root_representation_re[b], root_representation_im[b], &rr, &ri);
                }
                const size_t ix = (size_t)row * nr + (size_t)root;
                const double dr = rr - tangent_re[ix], di = ri - tangent_im[ix];
                defect2 += dr * dr + di * di;
            }
    }
    free(temporary_re); free(temporary_im);
    return isfinite(defect2) && sqrt(defect2) <= tolerance * (double)(dimension + n_states + 1)
        ? AIM_OK : AIM_ERR_UNSUPPORTED;
}

static double aim_kr_public_ci_time_reverse_defect(
    int32_t dimension,
    int32_t n_states,
    const double *vectors_re,
    const double *vectors_im,
    const int32_t *det_partner,
    const double *det_phase_re,
    const double *det_phase_im,
    const int32_t *root_partner,
    const double *root_phase_re,
    const double *root_phase_im)
{
    double defect = 0.0;
    for (int32_t root = 0; root < n_states; ++root)
        for (int32_t row = 0; row < dimension; ++row) {
            const int32_t br = det_partner[row];
            const size_t source = (size_t)br * (size_t)n_states + (size_t)root;
            const size_t target = (size_t)row * (size_t)n_states + (size_t)root_partner[root];
            const double tr_re = det_phase_re[br] * vectors_re[source] + det_phase_im[br] * vectors_im[source];
            const double tr_im = det_phase_im[br] * vectors_re[source] - det_phase_re[br] * vectors_im[source];
            const double want_re = root_phase_re[root] * vectors_re[target] - root_phase_im[root] * vectors_im[target];
            const double want_im = root_phase_re[root] * vectors_im[target] + root_phase_im[root] * vectors_re[target];
            const double value = hypot(tr_re - want_re, tr_im - want_im);
            if (value > defect) defect = value;
        }
    return defect;
}

static void aim_kr_public_set_failure(aim_kr_gasscf_report *report, int32_t status, const char *detail)
{
    if (!report) return;
    memset(report, 0, sizeof(*report));
    report->ensemble.status = status;
    report->ensemble.aggregate_energy_hartree = NAN;
    report->ensemble.orbital_objective_hartree = NAN;
    report->ensemble.orbital_grad_max = NAN;
    report->overlap_defect = NAN;
    report->time_reversal_defect = NAN;
    report->joint_gradient_norm = NAN;
    report->ci_stiefel_residual_norm = NAN;
    report->zero_weight_root_residual_norm = NAN;
    report->accepted_trust_radius = NAN;
    report->regularization_shift = NAN;
    if (detail) {
        snprintf(report->ensemble.detail, sizeof(report->ensemble.detail), "%s", detail);
        snprintf(report->detail, sizeof(report->detail), "%s", detail);
    }
}

static int32_t aim_kr_public_symmetry_scope(const aim_4c_native_span_certificate *source)
{
    if (source->n_geometry_operations <= 0) return AIM_KR_GASSCF_SYMMETRY_UNKNOWN;
    if (source->n_atoms == 1) return AIM_KR_GASSCF_ATOMIC_FINITE_SUBGROUP;
    if (source->geometry_is_axial) return AIM_KR_GASSCF_AXIAL_FINITE_SUBGROUP;
    return AIM_KR_GASSCF_FINITE_POINT_GROUP;
}

static void aim_kr_public_copy_certificate(
    const aim_4c_native_span_certificate *source,
    const aim_sym_group *group,
    aim_kr_gasscf_certificate *target)
{
    memset(target, 0, sizeof(*target));
    target->n_atoms = source->n_atoms;
    target->n_ao = source->n_ao;
    target->overlap_rank = source->overlap_rank;
    target->n_spinors = source->n_spinors;
    target->n_kramers_pairs = source->n_kramers_pairs;
    target->fixed_projector_rank = source->fixed_projector_rank;
    target->kinetic_balance = source->kinetic_balance;
    target->normalization_verified = source->normalization_verified;
    target->finite_nucleus_mode = source->finite_nucleus_mode;
    target->n_geometry_operations = source->n_geometry_operations;
    target->symmetry_scope = aim_kr_public_symmetry_scope(source);
    target->n_spatial_operations = source->n_spatial_operations;
    target->n_double_group_elements = source->n_double_group_elements;
    target->c_light = source->c_light;
    target->overlap_cutoff = source->overlap_cutoff;
    target->overlap_min_retained = source->overlap_min_retained;
    target->overlap_max = source->overlap_max;
    target->negative_energy_max_ha = source->negative_energy_max_ha;
    target->positive_energy_min_ha = source->positive_energy_min_ha;
    target->spectral_gap_ha = source->spectral_gap_ha;
    target->spectral_gap_lower_bound_ha = source->spectral_gap_lower_bound_ha;
    target->maximum_eigen_residual_ha = source->maximum_eigen_residual_ha;
    target->maximum_eigen_orthogonality_defect = source->maximum_eigen_orthogonality_defect;
    target->spinor_overlap_defect = source->spinor_overlap_defect;
    target->one_body_parity_defect_ha = source->one_body_parity_defect_ha;
    target->symmetry_leakage = source->symmetry_leakage;
    memcpy(target->basis_name, source->basis_name, sizeof(target->basis_name));
    memcpy(target->nuclear_model, source->nuclear_model, sizeof(target->nuclear_model));
    memcpy(target->projector_convention, source->projector_convention, sizeof(target->projector_convention));
    memcpy(target->one_body_operator, source->one_body_operator, sizeof(target->one_body_operator));
    if (group) {
        /* Name the finite matrices actually tested. The geometry can have
         * a continuous axis, whose generators are outside this certificate. */
        aim_sym_group finite_group = *group;
        finite_group.is_axial_exact = 0;
        aim_sym_assign_label(&finite_group);
        memcpy(target->spatial_group, finite_group.schoenflies, sizeof(target->spatial_group));
    }
}

static aim_gasscf_ensemble_spec *aim_kr_public_clone_state_spec(const aim_gasscf_ensemble_spec *source)
{
    return aim_gasscf_ensemble_spec_clone_internal(source);
}

static int32_t aim_kr_public_request_supported(const aim_gasscf_ensemble_spec *states)
{
    if (!states) return AIM_ERR_UNSUPPORTED;
    const size_t n_states = aim_gasscf_ensemble_spec_state_count(states);
    if (n_states == 0u || n_states > (size_t)AIM_KR_PUBLIC_MAX_DETERMINANTS) return AIM_ERR_UNSUPPORTED;
    const size_t n_corepresentations = aim_gasscf_ensemble_spec_corepresentation_count_internal(states);
    if (aim_gasscf_ensemble_spec_multiplet_count(states) != 0u) return AIM_ERR_UNSUPPORTED;
    if (n_corepresentations > 0u) {
        if (!aim_gasscf_ensemble_spec_requires_symmetry_restored(states)) return AIM_ERR_PRECISION;
        size_t covered = 0u;
        for (size_t bundle = 0u; bundle < n_corepresentations; ++bundle) {
            aim_gasscf_corep_request_internal identity;
            size_t first_state = 0u, bundle_count = 0u;
            int32_t rc = aim_gasscf_ensemble_spec_corepresentation_request_internal(
                states, bundle, &identity);
            if (rc == AIM_OK) rc = aim_gasscf_ensemble_spec_corepresentation_state_range_internal(
                states, bundle, &first_state, &bundle_count);
            if (rc != AIM_OK) return rc;
            if (bundle_count != (size_t)identity.state_count || first_state > n_states ||
                bundle_count > n_states - first_state) return AIM_ERR_PRECISION;
            for (size_t member = 0u; member < bundle_count; ++member) {
                const size_t state_index = first_state + member;
                aim_gasscf_state_request request;
                rc = aim_gasscf_ensemble_spec_state_request(states, state_index, &request);
                if (rc != AIM_OK) return rc;
                if (aim_gasscf_ensemble_spec_state_corepresentation_index_internal(states, state_index) !=
                        (int32_t)bundle || request.has_multiplicity || request.spin_sector || request.selected ||
                    request.symmetry_group == NULL || request.symmetry_fingerprint == NULL || request.irrep == NULL ||
                    strcmp(request.symmetry_group, identity.double_group) != 0 ||
                    strcmp(request.symmetry_fingerprint, identity.symmetry_fingerprint) != 0 ||
                    strcmp(request.irrep, identity.corepresentation) != 0 ||
                    request.irrep_dimension != identity.real_irrep_dimension || request.irrep_component != -1 ||
                    request.ordinal_kind != AIM_GASSCF_ORDINAL_SECTOR_LOCAL || request.ordinal_index_base != 0 ||
                    request.ordinal != identity.multiplet_ordinal * (int64_t)bundle_count + (int64_t)member)
                    return AIM_ERR_UNSUPPORTED;
                if (request.raw_weight > 0.0 &&
                    aim_gasscf_ensemble_spec_normalized_weight(states, state_index) == 0.0)
                    return AIM_ERR_UNSUPPORTED;
                ++covered;
            }
        }
        if (covered != n_states) return AIM_ERR_PRECISION;
        return AIM_OK;
    }
    if (aim_gasscf_ensemble_spec_requires_symmetry_restored(states)) return AIM_ERR_UNSUPPORTED;
    for (size_t i = 0u; i < n_states; ++i) {
        aim_gasscf_state_request request;
        const int32_t rc = aim_gasscf_ensemble_spec_state_request(states, i, &request);
        if (rc != AIM_OK) return rc;
        if (request.raw_weight > 0.0 &&
            aim_gasscf_ensemble_spec_normalized_weight(states, i) == 0.0) return AIM_ERR_UNSUPPORTED;
        if (request.has_multiplicity || request.symmetry_group || request.symmetry_fingerprint || request.irrep ||
            request.irrep_dimension != 0 || request.irrep_component != -1 || request.spin_sector ||
            request.ordinal_kind != AIM_GASSCF_ORDINAL_SECTOR_LOCAL ||
            request.ordinal_index_base != 0 || request.ordinal != (int64_t)i)
            return AIM_ERR_UNSUPPORTED;
    }
    return AIM_OK;
}

static const char *aim_kr_public_request_refusal_detail(const aim_gasscf_ensemble_spec *states)
{
    if (!states) return "a native KR state request list is required";
    if (aim_gasscf_ensemble_spec_corepresentation_count_internal(states) > 0u)
        return "native KR corepresentation requests must match the exact rebuilt double-group identity and a complete energy-isolated T bundle";
    if (aim_gasscf_ensemble_spec_multiplet_count(states) > 0u ||
        aim_gasscf_ensemble_spec_requires_symmetry_restored(states))
        return "native KR requires its exact double-group corepresentation request constructor for labeled symmetry bundles";
    const size_t n_states = aim_gasscf_ensemble_spec_state_count(states);
    for (size_t i = 0u; i < n_states; ++i) {
        aim_gasscf_state_request request;
        if (aim_gasscf_ensemble_spec_state_request(states, i, &request) != AIM_OK)
            return "could not read the shared GASSCF state request list";
        if (request.raw_weight > 0.0 && aim_gasscf_ensemble_spec_normalized_weight(states, i) == 0.0)
            return "native KR refuses a positive raw state weight that underflows to normalized zero";
        if (request.has_multiplicity || request.symmetry_group || request.symmetry_fingerprint || request.irrep ||
            request.irrep_dimension != 0 || request.irrep_component != -1 || request.spin_sector ||
            request.ordinal_kind != AIM_GASSCF_ORDINAL_SECTOR_LOCAL ||
            request.ordinal_index_base != 0 || request.ordinal != (int64_t)i)
            return "native KR accepts only consecutive zero-based sector-local ordinals in one fixed full-GAS Hilbert space";
    }
    return "native KR request is outside the bounded supported root bundle";
}

int32_t aim_kr_gasscf_corepresentation_spec_create(
    size_t n_corepresentations,
    const aim_kr_gasscf_corepresentation_request *corepresentations,
    aim_gasscf_ensemble_spec **states_out)
{
    if (!states_out) return AIM_ERR_ARG;
    *states_out = NULL;
    if (!corepresentations || n_corepresentations == 0u ||
        n_corepresentations > SIZE_MAX / sizeof(aim_gasscf_corep_request_internal)) return AIM_ERR_ARG;
    aim_gasscf_corep_request_internal *requests = (aim_gasscf_corep_request_internal *)malloc(
        n_corepresentations * sizeof(*requests));
    if (!requests) return AIM_ERR_NOMEM;
    for (size_t i = 0u; i < n_corepresentations; ++i) {
        requests[i] = (aim_gasscf_corep_request_internal){
            .has_bundle_id = corepresentations[i].has_bundle_id,
            .bundle_id = corepresentations[i].bundle_id,
            .double_group = corepresentations[i].double_group,
            .symmetry_fingerprint = corepresentations[i].symmetry_fingerprint,
            .corepresentation = corepresentations[i].corepresentation,
            .real_irrep_dimension = corepresentations[i].real_irrep_dimension,
            .schur_dimension = corepresentations[i].schur_dimension,
            .central_character = corepresentations[i].central_character,
            .time_reversal_square = corepresentations[i].time_reversal_square,
            .state_count = corepresentations[i].state_count,
            .multiplet_ordinal = corepresentations[i].multiplet_ordinal,
            .raw_weight = corepresentations[i].raw_weight
        };
    }
    const int32_t rc = aim_gasscf_ensemble_spec_create_corepresentations_internal(
        n_corepresentations, requests, states_out);
    free(requests);
    return rc;
}

static int32_t aim_kr_public_spec_validate(const aim_kr_gasscf_spec *spec, size_t n_states)
{
    if (!spec || !spec->pair_space || spec->n_kramers_pairs < 1 || spec->n_kramers_pairs > 16 ||
        spec->n_electrons < 0 || spec->n_electrons > 2 * spec->n_kramers_pairs ||
        spec->n_gas < 1 || spec->n_gas > AIM_GASSCF_MAX_SPACES || spec->max_determinants < 1 ||
        spec->max_determinants > AIM_KR_PUBLIC_MAX_DETERMINANTS || n_states == 0u ||
        n_states > (size_t)spec->max_determinants || n_states > (size_t)INT32_MAX ||
        spec->accept_unconverged < 0 || spec->accept_unconverged > 1 ||
        (spec->operator_kind != AIM_KR_GASSCF_DC && spec->operator_kind != AIM_KR_GASSCF_DCG &&
         spec->operator_kind != AIM_KR_GASSCF_DCB) ||
        !isfinite(spec->c_light) || !isfinite(spec->overlap_relative_cutoff) ||
        !isfinite(spec->positive_gap_minimum_ha) || !isfinite(spec->eigensolver_tolerance) ||
        !isfinite(spec->grad_tolerance) || !isfinite(spec->residual_tolerance) ||
        !isfinite(spec->degeneracy_tolerance) || !isfinite(spec->numerical_tolerance) ||
        !isfinite(spec->initial_trust_radius)) return AIM_ERR_ARG;
    for (int32_t gas = 0; gas < spec->n_gas; ++gas)
        if (spec->gas_norb[gas] < 1 || spec->cum_min[gas] < 0 || spec->cum_max[gas] < spec->cum_min[gas])
            return AIM_ERR_ARG;
    for (int32_t gas = spec->n_gas; gas < AIM_GASSCF_MAX_SPACES; ++gas)
        if (spec->gas_norb[gas] != 0 || spec->cum_min[gas] != 0 || spec->cum_max[gas] != 0)
            return AIM_ERR_ARG;
    return AIM_OK;
}

static void aim_kr_public_operator_spec(
    const aim_kr_gasscf_spec *source,
    int32_t n_states,
    aim_gasscf_kr_operator_spec *target)
{
    memset(target, 0, sizeof(*target));
    target->n_electrons = source->n_electrons;
    target->n_gas = source->n_gas;
    memcpy(target->gas_norb, source->gas_norb, sizeof(target->gas_norb));
    memcpy(target->cum_min, source->cum_min, sizeof(target->cum_min));
    memcpy(target->cum_max, source->cum_max, sizeof(target->cum_max));
    target->n_states = n_states;
    target->max_determinants = source->max_determinants;
    target->max_iterations = source->max_iterations;
    target->max_backtracks = source->max_backtracks;
    target->grad_tolerance = source->grad_tolerance;
    target->residual_tolerance = source->residual_tolerance;
    target->degeneracy_tolerance = source->degeneracy_tolerance;
    target->numerical_tolerance = source->numerical_tolerance;
    target->initial_trust_radius = source->initial_trust_radius;
}

static int32_t aim_kr_public_corep_state_count(
    int32_t real_dimension, int32_t schur_dimension, int32_t time_reversal_square, int32_t *count_out)
{
    if (!count_out || real_dimension < 1 || real_dimension > 32 ||
        (schur_dimension != 1 && schur_dimension != 2 && schur_dimension != 4) ||
        (time_reversal_square != 1 && time_reversal_square != -1)) return AIM_ERR_ARG;
    int32_t count = real_dimension;
    if (schur_dimension == 1 && time_reversal_square == -1) {
        if (real_dimension > INT32_MAX / 2) return AIM_ERR_RANGE;
        count = 2 * real_dimension;
    } else if (schur_dimension == 4 && time_reversal_square == -1) {
        if ((real_dimension & 1) != 0) return AIM_ERR_UNSUPPORTED;
        count = real_dimension / 2;
    }
    if (count < 1 || (time_reversal_square == -1 && (count & 1) != 0)) return AIM_ERR_UNSUPPORTED;
    *count_out = count;
    return AIM_OK;
}

int32_t aim_kr_gasscf_symmetry_catalog_create(
    aim_ctx *ctx, int32_t n_atoms, const double *nuclear_charges, const double *atom_xyz_bohr,
    const aim_kr_gasscf_spec *spec, aim_kr_gasscf_symmetry_catalog **catalog_out)
{
    if (!catalog_out) return AIM_ERR_ARG;
    *catalog_out = NULL;
    aim_error_detail_clear();
    int32_t rc = aim_kr_public_spec_validate(spec, 1u);
    if (rc != AIM_OK || n_atoms < 1 || !nuclear_charges || !atom_xyz_bohr)
        return rc == AIM_OK ? AIM_ERR_ARG : rc;
    aim_4c_native_span_options options = {
        spec->basis_name, spec->nuclear_zeta, spec->c_light, spec->overlap_relative_cutoff,
        spec->positive_gap_minimum_ha, spec->eigensolver_tolerance
    };
    aim_4c_native_span native;
    memset(&native, 0, sizeof(native));
    rc = aim_4c_native_span_build(ctx, n_atoms, nuclear_charges, atom_xyz_bohr, &options, &native);
    if (rc != AIM_OK) {
        aim_error_detail_set("KR symmetry catalog: native RKB span construction failed (status %d)", (int)rc);
        return rc;
    }
    if (native.certificate.n_spinors < 2 || native.certificate.n_kramers_pairs != spec->n_kramers_pairs ||
        native.certificate.n_certified_spatial_operations < 1 ||
        native.certificate.n_certified_spatial_operations != native.spatial_group.n_ops ||
        native.double_group.n_elements != 2 * native.spatial_group.n_ops ||
        native.certificate.n_double_group_elements != native.double_group.n_elements) {
        aim_error_detail_set("KR symmetry catalog: native span certificate mismatch (spinors %d, pairs %d, "
            "certified spatial %d/%d, double-group elements %d/%d)",
            (int)native.certificate.n_spinors, (int)native.certificate.n_kramers_pairs,
            (int)native.certificate.n_certified_spatial_operations, (int)native.spatial_group.n_ops,
            (int)native.certificate.n_double_group_elements, (int)native.double_group.n_elements);
        aim_4c_native_span_free(&native);
        return AIM_ERR_UNSUPPORTED;
    }
    const double tolerance = fmax(1e-12, fmin(1e-8,
        spec->numerical_tolerance > 0.0 ? spec->numerical_tolerance : 1e-9));
    aim_sym_rep *rep = NULL;
    rc = aim_sym_double_group_real_irreps(&native.double_group, tolerance, &rep);
    if (rc != AIM_OK) {
        if (!aim_last_error_detail()[0])
            aim_error_detail_set("KR symmetry catalog: real irrep decomposition failed for %s double group "
                "with %d elements (status %d, tolerance %.3e)",
                native.spatial_group.schoenflies[0] ? native.spatial_group.schoenflies : "unnamed",
                (int)native.double_group.n_elements, (int)rc, tolerance);
        aim_4c_native_span_free(&native);
        return rc;
    }
    const int32_t tr_square = (spec->n_electrons & 1) != 0 ? -1 : 1;
    const int32_t central_sign_expected = tr_square;
    const int32_t central = native.double_group.central_element;
    const int32_t n_irrep = aim_sym_rep_n_irrep(rep);
    aim_kr_gasscf_symmetry_catalog *catalog = (aim_kr_gasscf_symmetry_catalog *)calloc(1u, sizeof(*catalog));
    if (!catalog) rc = AIM_ERR_NOMEM;
    if (rc == AIM_OK) {
        catalog->corepresentation = (aim_kr_gasscf_corep_entry *)calloc((size_t)n_irrep,
            sizeof(*catalog->corepresentation));
        if (!catalog->corepresentation) rc = AIM_ERR_NOMEM;
    }
    if (rc == AIM_OK) catalog->operation_count = native.double_group.n_elements;
    int32_t central_match_count = 0;
    int32_t state_count_refusal_count = 0;
    for (int32_t irrep = 0; irrep < n_irrep && rc == AIM_OK; ++irrep) {
        const int32_t dimension = aim_sym_rep_irrep_dim(rep, irrep);
        const int32_t schur = aim_sym_rep_irrep_schur_dim(rep, irrep);
        double central_character = NAN;
        rc = aim_sym_rep_character(rep, irrep, central, &central_character);
        if (rc != AIM_OK) break;
        if (!isfinite(central_character) || dimension < 1 ||
            fabs(fabs(central_character / (double)dimension) - 1.0) > 100.0 * tolerance) {
            aim_error_detail_set("KR symmetry catalog: generated irrep %d has invalid central character "
                "(dimension %d, character %.17g, tolerance %.3e)",
                (int)irrep, (int)dimension, central_character, tolerance);
            rc = AIM_ERR_PRECISION;
            break;
        }
        const int32_t central_sign = central_character < 0.0 ? -1 : 1;
        if (central_sign != central_sign_expected) continue;
        ++central_match_count;
        aim_kr_gasscf_corep_entry *entry = &catalog->corepresentation[catalog->n_corepresentations];
        int32_t partner_count = 0;
        rc = aim_sym_rep_identity(rep, irrep, entry->fingerprint, sizeof(entry->fingerprint),
            entry->corepresentation, sizeof(entry->corepresentation),
            &entry->real_irrep_dimension, &partner_count);
        if (rc != AIM_OK) {
            aim_error_detail_set("KR symmetry catalog: canonical identity failed for central-sign %d "
                "irrep %d (dimension %d, Schur dimension %d, status %d)",
                (int)central_sign, (int)irrep, (int)dimension, (int)schur, (int)rc);
            break;
        }
        if (entry->real_irrep_dimension != dimension || partner_count != dimension ||
            schur < 1 || schur > 4 || (schur != 1 && schur != 2 && schur != 4)) {
            aim_error_detail_set("KR symmetry catalog: inconsistent real irrep identity for irrep %d "
                "(dimension %d/%d, partner count %d)",
                (int)irrep, (int)entry->real_irrep_dimension, (int)dimension, (int)partner_count);
            rc = AIM_ERR_PRECISION;
            break;
        }
        const int group_chars = snprintf(entry->double_group, sizeof(entry->double_group),
            "AIM-double:%s", native.spatial_group.schoenflies);
        if (group_chars < 0 || (size_t)group_chars >= sizeof(entry->double_group)) {
            rc = AIM_ERR_RANGE;
            break;
        }
        entry->schur_dimension = schur;
        entry->central_character = central_sign;
        entry->time_reversal_square = tr_square;
        rc = aim_kr_public_corep_state_count(dimension, schur, tr_square, &entry->state_count);
        if (rc == AIM_OK) ++catalog->n_corepresentations;
        else {
            ++state_count_refusal_count;
            aim_error_detail_set("KR symmetry catalog: no supported T-compatible state bundle for "
                "irrep %d (real dimension %d, Schur dimension %d, T^2 %d, status %d)",
                (int)irrep, (int)dimension, (int)schur, (int)tr_square, (int)rc);
        }
    }
    if (rc == AIM_OK && catalog->n_corepresentations == 0u) {
        aim_error_detail_set("KR symmetry catalog: no supported corepresentations in %s double group "
            "(elements %d, real irreps %d, central sign %d, central matches %d, state-count refusals %d)",
            native.spatial_group.schoenflies[0] ? native.spatial_group.schoenflies : "unnamed",
            (int)native.double_group.n_elements, (int)n_irrep, (int)central_sign_expected,
            (int)central_match_count, (int)state_count_refusal_count);
        rc = AIM_ERR_UNSUPPORTED;
    }
    if (rc == AIM_OK) *catalog_out = catalog;
    else aim_kr_gasscf_symmetry_catalog_destroy(catalog);
    aim_sym_rep_destroy(rep);
    aim_4c_native_span_free(&native);
    return rc;
}

void aim_kr_gasscf_symmetry_catalog_destroy(aim_kr_gasscf_symmetry_catalog *catalog)
{
    if (!catalog) return;
    free(catalog->corepresentation);
    free(catalog);
}

int32_t aim_kr_gasscf_symmetry_catalog_operation_count(const aim_kr_gasscf_symmetry_catalog *catalog)
{
    return catalog ? catalog->operation_count : 0;
}

size_t aim_kr_gasscf_symmetry_catalog_corepresentation_count(const aim_kr_gasscf_symmetry_catalog *catalog)
{
    return catalog ? catalog->n_corepresentations : 0u;
}

int32_t aim_kr_gasscf_symmetry_catalog_corepresentation(
    const aim_kr_gasscf_symmetry_catalog *catalog, size_t index,
    aim_kr_gasscf_corepresentation_identity *identity_out)
{
    if (!catalog || !identity_out) return AIM_ERR_ARG;
    if (index >= catalog->n_corepresentations) return AIM_ERR_RANGE;
    const aim_kr_gasscf_corep_entry *entry = &catalog->corepresentation[index];
    *identity_out = (aim_kr_gasscf_corepresentation_identity){
        .double_group = entry->double_group,
        .symmetry_fingerprint = entry->fingerprint,
        .corepresentation = entry->corepresentation,
        .real_irrep_dimension = entry->real_irrep_dimension,
        .schur_dimension = entry->schur_dimension,
        .central_character = entry->central_character,
        .time_reversal_square = entry->time_reversal_square,
        .state_count = entry->state_count
    };
    return AIM_OK;
}

static double aim_kr_public_nuclear_repulsion(const aim_4c_spinor_integrals *integrals)
{
    if (!integrals || integrals->n_atoms < 0 || !integrals->atomic_Z || !integrals->atom_xyz) return NAN;
    double energy = 0.0;
    for (int32_t a = 0; a < integrals->n_atoms; ++a)
        for (int32_t b = 0; b < a; ++b) {
            const double dx = integrals->atom_xyz[3 * a] - integrals->atom_xyz[3 * b];
            const double dy = integrals->atom_xyz[3 * a + 1] - integrals->atom_xyz[3 * b + 1];
            const double dz = integrals->atom_xyz[3 * a + 2] - integrals->atom_xyz[3 * b + 2];
            const double radius = sqrt(dx * dx + dy * dy + dz * dz);
            if (!(radius > 0.0) || !isfinite(radius)) return NAN;
            const double za = integrals->nuclear_zeta ? integrals->nuclear_zeta[a] : 0.0;
            const double zb = integrals->nuclear_zeta ? integrals->nuclear_zeta[b] : 0.0;
            double zeff = 0.0;
            if (za > 0.0 && zb > 0.0) zeff = za * zb / (za + zb);
            else if (za > 0.0) zeff = za;
            else if (zb > 0.0) zeff = zb;
            const double radial = zeff > 0.0 ? erf(sqrt(zeff) * radius) / radius : 1.0 / radius;
            energy += integrals->atomic_Z[a] * integrals->atomic_Z[b] * radial;
        }
    return isfinite(energy) ? energy : NAN;
}

static int32_t aim_kr_public_transform_operator(
    int32_t n_spinors,
    const double *unitary_re,
    const double *unitary_im,
    const double *h_re,
    const double *h_im,
    const double *g_re,
    const double *g_im,
    double *out_h_re,
    double *out_h_im,
    double *out_g_re,
    double *out_g_im)
{
    const size_t n = (size_t)n_spinors;
    const size_t n2 = n * n, n4 = n2 * n2;
    double *tmp1_re = (double *)malloc(n4 * sizeof(double));
    double *tmp1_im = (double *)malloc(n4 * sizeof(double));
    double *tmp2_re = (double *)malloc(n4 * sizeof(double));
    double *tmp2_im = (double *)malloc(n4 * sizeof(double));
    if (!tmp1_re || !tmp1_im || !tmp2_re || !tmp2_im) {
        free(tmp1_re); free(tmp1_im); free(tmp2_re); free(tmp2_im);
        return AIM_ERR_NOMEM;
    }
    for (int32_t p = 0; p < n_spinors; ++p)
        for (int32_t q = 0; q < n_spinors; ++q) {
            double rr = 0.0, ri = 0.0;
            for (int32_t a = 0; a < n_spinors; ++a)
                for (int32_t b = 0; b < n_spinors; ++b) {
                    double tr = 0.0, ti = 0.0;
                    aim_kr_public_zadd(unitary_re[(size_t)a * n + (size_t)p],
                                       -unitary_im[(size_t)a * n + (size_t)p],
                                       h_re[(size_t)a * n + (size_t)b], h_im[(size_t)a * n + (size_t)b],
                                       &tr, &ti);
                    aim_kr_public_zadd(tr, ti, unitary_re[(size_t)b * n + (size_t)q],
                                       unitary_im[(size_t)b * n + (size_t)q], &rr, &ri);
                }
            out_h_re[(size_t)p * n + (size_t)q] = rr;
            out_h_im[(size_t)p * n + (size_t)q] = ri;
        }
    for (int32_t p = 0; p < n_spinors; ++p)
        for (int32_t r = 0; r < n_spinors; ++r)
            for (int32_t q = 0; q < n_spinors; ++q)
                for (int32_t s = 0; s < n_spinors; ++s) {
                    double rr = 0.0, ri = 0.0;
                    for (int32_t a = 0; a < n_spinors; ++a)
                        aim_kr_public_zadd(unitary_re[(size_t)a * n + (size_t)p],
                                           -unitary_im[(size_t)a * n + (size_t)p],
                                           g_re[aim_kr_public_i4(n, (size_t)a, (size_t)r, (size_t)q, (size_t)s)],
                                           g_im[aim_kr_public_i4(n, (size_t)a, (size_t)r, (size_t)q, (size_t)s)],
                                           &rr, &ri);
                    const size_t ix = aim_kr_public_i4(n, (size_t)p, (size_t)r, (size_t)q, (size_t)s);
                    tmp1_re[ix] = rr; tmp1_im[ix] = ri;
                }
    for (int32_t p = 0; p < n_spinors; ++p)
        for (int32_t r = 0; r < n_spinors; ++r)
            for (int32_t q = 0; q < n_spinors; ++q)
                for (int32_t s = 0; s < n_spinors; ++s) {
                    double rr = 0.0, ri = 0.0;
                    for (int32_t b = 0; b < n_spinors; ++b)
                        aim_kr_public_zadd(unitary_re[(size_t)b * n + (size_t)r],
                                           -unitary_im[(size_t)b * n + (size_t)r],
                                           tmp1_re[aim_kr_public_i4(n, (size_t)p, (size_t)b, (size_t)q, (size_t)s)],
                                           tmp1_im[aim_kr_public_i4(n, (size_t)p, (size_t)b, (size_t)q, (size_t)s)],
                                           &rr, &ri);
                    const size_t ix = aim_kr_public_i4(n, (size_t)p, (size_t)r, (size_t)q, (size_t)s);
                    tmp2_re[ix] = rr; tmp2_im[ix] = ri;
                }
    for (int32_t p = 0; p < n_spinors; ++p)
        for (int32_t r = 0; r < n_spinors; ++r)
            for (int32_t q = 0; q < n_spinors; ++q)
                for (int32_t s = 0; s < n_spinors; ++s) {
                    double rr = 0.0, ri = 0.0;
                    for (int32_t c = 0; c < n_spinors; ++c)
                        aim_kr_public_zadd(tmp2_re[aim_kr_public_i4(n, (size_t)p, (size_t)r, (size_t)c, (size_t)s)],
                                           tmp2_im[aim_kr_public_i4(n, (size_t)p, (size_t)r, (size_t)c, (size_t)s)],
                                           unitary_re[(size_t)c * n + (size_t)q],
                                           unitary_im[(size_t)c * n + (size_t)q], &rr, &ri);
                    const size_t ix = aim_kr_public_i4(n, (size_t)p, (size_t)r, (size_t)q, (size_t)s);
                    tmp1_re[ix] = rr; tmp1_im[ix] = ri;
                }
    for (int32_t p = 0; p < n_spinors; ++p)
        for (int32_t r = 0; r < n_spinors; ++r)
            for (int32_t q = 0; q < n_spinors; ++q)
                for (int32_t s = 0; s < n_spinors; ++s) {
                    double rr = 0.0, ri = 0.0;
                    for (int32_t d = 0; d < n_spinors; ++d)
                        aim_kr_public_zadd(tmp1_re[aim_kr_public_i4(n, (size_t)p, (size_t)r, (size_t)q, (size_t)d)],
                                           tmp1_im[aim_kr_public_i4(n, (size_t)p, (size_t)r, (size_t)q, (size_t)d)],
                                           unitary_re[(size_t)d * n + (size_t)s],
                                           unitary_im[(size_t)d * n + (size_t)s], &rr, &ri);
                    const size_t ix = aim_kr_public_i4(n, (size_t)p, (size_t)r, (size_t)q, (size_t)s);
                    out_g_re[ix] = rr; out_g_im[ix] = ri;
                }
    free(tmp1_re); free(tmp1_im); free(tmp2_re); free(tmp2_im);
    if (!aim_kr_complex_arrays_finite(n2, out_h_re, out_h_im) ||
        !aim_kr_complex_arrays_finite(n4, out_g_re, out_g_im)) return AIM_ERR_PRECISION;
    return AIM_OK;
}

static void aim_kr_public_transform_matrix(
    int32_t n,
    const double *unitary_re,
    const double *unitary_im,
    const double *matrix_re,
    const double *matrix_im,
    double *out_re,
    double *out_im)
{
    const size_t ns = (size_t)n;
    for (int32_t p = 0; p < n; ++p)
        for (int32_t q = 0; q < n; ++q) {
            double rr = 0.0, ri = 0.0;
            for (int32_t a = 0; a < n; ++a)
                for (int32_t b = 0; b < n; ++b) {
                    double tr = 0.0, ti = 0.0;
                    aim_kr_public_zadd(unitary_re[(size_t)a * ns + (size_t)p],
                                       -unitary_im[(size_t)a * ns + (size_t)p],
                                       matrix_re[(size_t)a * ns + (size_t)b],
                                       matrix_im[(size_t)a * ns + (size_t)b], &tr, &ti);
                    aim_kr_public_zadd(tr, ti, unitary_re[(size_t)b * ns + (size_t)q],
                                       unitary_im[(size_t)b * ns + (size_t)q], &rr, &ri);
                }
            out_re[(size_t)p * ns + (size_t)q] = rr;
            out_im[(size_t)p * ns + (size_t)q] = ri;
        }
}

static double aim_kr_public_group_operator_defect(
    int32_t n_spinors,
    int32_t n_elements,
    const double *group_re,
    const double *group_im,
    const double *h_re,
    const double *h_im,
    const double *g_re,
    const double *g_im)
{
    if (n_spinors < 1 || n_elements < 1 || !group_re || !group_im || !h_re || !h_im || !g_re || !g_im)
        return INFINITY;
    const size_t n = (size_t)n_spinors, n2 = n * n, n4 = n2 * n2;
    double *transformed_h_re = (double *)malloc(n2 * sizeof(double));
    double *transformed_h_im = (double *)malloc(n2 * sizeof(double));
    double *transformed_g_re = (double *)malloc(n4 * sizeof(double));
    double *transformed_g_im = (double *)malloc(n4 * sizeof(double));
    if (!transformed_h_re || !transformed_h_im || !transformed_g_re || !transformed_g_im) {
        free(transformed_h_re); free(transformed_h_im); free(transformed_g_re); free(transformed_g_im);
        return INFINITY;
    }
    const int32_t zero_two_body = aim_kr_public_max_abs(n4, g_re, g_im) == 0.0;
    double defect = 0.0;
    for (int32_t element = 0; element < n_elements; ++element) {
        const size_t offset = (size_t)element * n2;
        if (zero_two_body) {
            aim_kr_public_transform_matrix(
                n_spinors, group_re + offset, group_im + offset, h_re, h_im,
                transformed_h_re, transformed_h_im);
            for (size_t ix = 0u; ix < n2; ++ix) {
                const double difference = hypot(transformed_h_re[ix] - h_re[ix], transformed_h_im[ix] - h_im[ix]);
                if (difference > defect) defect = difference;
            }
        } else {
            const int32_t rc = aim_kr_public_transform_operator(
                n_spinors, group_re + offset, group_im + offset,
                h_re, h_im, g_re, g_im,
                transformed_h_re, transformed_h_im, transformed_g_re, transformed_g_im);
            if (rc != AIM_OK) {
                defect = INFINITY;
                break;
            }
            for (size_t ix = 0u; ix < n2; ++ix) {
                const double difference = hypot(transformed_h_re[ix] - h_re[ix], transformed_h_im[ix] - h_im[ix]);
                if (difference > defect) defect = difference;
            }
            for (size_t ix = 0u; ix < n4; ++ix) {
                const double difference = hypot(transformed_g_re[ix] - g_re[ix], transformed_g_im[ix] - g_im[ix]);
                if (difference > defect) defect = difference;
            }
        }
    }
    free(transformed_h_re); free(transformed_h_im); free(transformed_g_re); free(transformed_g_im);
    return defect;
}

static int32_t aim_kr_public_certify_root_bundles(aim_kr_gasscf_result *result)
{
    if (!result || !result->report.ensemble.converged) return AIM_ERR_ARG;
    const int32_t n = result->native.span.n_spinors;
    const int32_t nd = result->n_determinants;
    const int32_t nr = (int32_t)aim_gasscf_ensemble_spec_state_count(result->states);
    const int32_t ng = result->native.double_group.n_elements;
    if (n < 2 || n > AIM_KR_PUBLIC_MAX_SPINORS || nd < 1 || nd > AIM_KR_PUBLIC_MAX_DETERMINANTS ||
        nr < 1 || nr > nd || ng < 1 || !result->determinants || !result->ci_re || !result->ci_im ||
        !result->native.time_reverse_partner || !result->native.time_reverse_phase_re ||
        !result->native.time_reverse_phase_im || !result->native.double_group.product ||
        !result->native.span.n_spinors) return AIM_ERR_UNSUPPORTED;
    const size_t ns = (size_t)n, nds = (size_t)nd, nrs = (size_t)nr;
    const size_t n2 = ns * ns, n4 = n2 * n2, nd2 = nds * nds, nvec = nds * nrs;
    if ((size_t)ng > SIZE_MAX / n2 / sizeof(double) ||
        (size_t)ng > SIZE_MAX / nd2 / sizeof(double) ||
        (size_t)ng > SIZE_MAX / nrs / nrs / sizeof(double) ||
        nd2 > SIZE_MAX / sizeof(double) || nvec > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    const size_t group_matrix_count = (size_t)ng * n2;
    const size_t root_rep_count = (size_t)ng * nrs * nrs;
    double *weights = (double *)malloc(nrs * sizeof(double));
    double *h_re = (double *)malloc(n2 * sizeof(double));
    double *h_im = (double *)malloc(n2 * sizeof(double));
    double *g_re = (double *)malloc(n4 * sizeof(double));
    double *g_im = (double *)malloc(n4 * sizeof(double));
    double *hamiltonian_re = (double *)malloc(nd2 * sizeof(double));
    double *hamiltonian_im = (double *)malloc(nd2 * sizeof(double));
    double *candidate_re = (double *)malloc(nvec * sizeof(double));
    double *candidate_im = (double *)malloc(nvec * sizeof(double));
    int32_t *det_partner = (int32_t *)malloc(nds * sizeof(int32_t));
    double *det_phase_re = (double *)malloc(nds * sizeof(double));
    double *det_phase_im = (double *)malloc(nds * sizeof(double));
    int32_t *root_partner = (int32_t *)malloc(nrs * sizeof(int32_t));
    double *root_phase_re = (double *)malloc(nrs * sizeof(double));
    double *root_phase_im = (double *)malloc(nrs * sizeof(double));
    double *root_energy = (double *)malloc(nrs * sizeof(double));
    double *root_residual = (double *)malloc(nrs * sizeof(double));
    double *root_overlap = (double *)malloc(nrs * sizeof(double));
    double *group_re = (double *)malloc(group_matrix_count * sizeof(double));
    double *group_im = (double *)malloc(group_matrix_count * sizeof(double));
    double *native_group_re = (double *)malloc(n2 * sizeof(double));
    double *native_group_im = (double *)malloc(n2 * sizeof(double));
    double *det_group_re = NULL, *det_group_im = NULL;
    double *root_rep_re = (double *)malloc(root_rep_count * sizeof(double));
    double *root_rep_im = (double *)malloc(root_rep_count * sizeof(double));
    aim_sym_rep *corep_rep = NULL;
    int32_t rc = AIM_ERR_NOMEM;
    if (!weights || !h_re || !h_im || !g_re || !g_im || !hamiltonian_re || !hamiltonian_im ||
        !candidate_re || !candidate_im || !det_partner || !det_phase_re || !det_phase_im ||
        !root_partner || !root_phase_re || !root_phase_im || !root_energy || !root_residual ||
        !root_overlap || !group_re || !group_im || !native_group_re || !native_group_im ||
        !root_rep_re || !root_rep_im) goto certify_cleanup;
    for (int32_t root = 0; root < nr; ++root)
        weights[root] = aim_gasscf_ensemble_spec_normalized_weight(result->states, (size_t)root);
    rc = aim_kr_public_transform_operator(
        n, result->orbital_unitary_re, result->orbital_unitary_im,
        result->integrals.h_re, result->integrals.h_im, result->integrals.g_re, result->integrals.g_im,
        h_re, h_im, g_re, g_im);
    if (rc != AIM_OK) goto certify_cleanup;
    rc = aim_gasscf_kr_ci_build_hamiltonian(
        n, nd, result->determinants, h_re, h_im, g_re, g_im,
        result->numerical_tolerance, hamiltonian_re, hamiltonian_im);
    if (rc != AIM_OK) goto certify_cleanup;
    rc = aim_gasscf_kr_ci_build_time_reverse_map(
        n, nd, result->determinants,
        result->native.time_reverse_partner, result->native.time_reverse_phase_re,
        result->native.time_reverse_phase_im, det_partner, det_phase_re, det_phase_im);
    if (rc != AIM_OK) goto certify_cleanup;
    for (int32_t element = 0; element < ng; ++element) {
        double leakage = INFINITY;
        rc = aim_4c_native_span_double_group_matrix(
            &result->native, element, native_group_re, native_group_im, &leakage);
        if (rc != AIM_OK || !isfinite(leakage) || leakage > 16.0 * result->integrals.normalization_tolerance) {
            rc = rc == AIM_OK ? AIM_ERR_UNSUPPORTED : rc;
            goto certify_cleanup;
        }
        aim_kr_public_transform_matrix(
            n, result->orbital_unitary_re, result->orbital_unitary_im,
            native_group_re, native_group_im,
            group_re + (size_t)element * n2, group_im + (size_t)element * n2);
    }
    const aim_gasscf_kr_group_action group = {
        ng, result->native.double_group.product, group_re, group_im
    };
    rc = aim_kr_group_build_determinant_actions(
        n, nd, result->determinants, &group, result->n_electrons,
        result->numerical_tolerance, &det_group_re, &det_group_im);
    if (rc != AIM_OK) goto certify_cleanup;
    const int32_t tr_square = (result->n_electrons & 1) ? -1 : 1;
    double cutoff_gap = NAN;
    const size_t n_corepresentations = aim_gasscf_ensemble_spec_corepresentation_count_internal(result->states);
    if (n_corepresentations == 0u) {
        rc = aim_gasscf_kr_ci_lowest_bundle(
            nd, nr, tr_square, det_partner, det_phase_re, det_phase_im,
            hamiltonian_re, hamiltonian_im, result->numerical_tolerance,
            result->degeneracy_tolerance, weights, candidate_re, candidate_im,
            root_partner, root_phase_re, root_phase_im, root_energy, root_residual, &cutoff_gap);
    } else {
        rc = aim_sym_double_group_real_irreps(&result->native.double_group,
                                               result->numerical_tolerance, &corep_rep);
        int32_t next_root = 0;
        char group_identity[32];
        const int group_chars = snprintf(group_identity, sizeof(group_identity), "AIM-double:%s",
                                         result->native.spatial_group.schoenflies);
        if (group_chars < 0 || (size_t)group_chars >= sizeof(group_identity)) rc = AIM_ERR_RANGE;
        for (size_t bundle = 0u; bundle < n_corepresentations && rc == AIM_OK; ++bundle) {
            aim_gasscf_corep_request_internal request;
            size_t first = 0u, state_count = 0u;
            rc = aim_gasscf_ensemble_spec_corepresentation_request_internal(
                result->states, bundle, &request);
            if (rc == AIM_OK) rc = aim_gasscf_ensemble_spec_corepresentation_state_range_internal(
                result->states, bundle, &first, &state_count);
            if (rc != AIM_OK) break;
            if (first != (size_t)next_root || state_count != (size_t)request.state_count ||
                !request.double_group || strcmp(request.double_group, group_identity) != 0 ||
                request.time_reversal_square != tr_square || request.central_character != tr_square) {
                rc = AIM_ERR_UNSUPPORTED;
                break;
            }
            int32_t irrep = -1;
            rc = aim_sym_rep_resolve_identity(corep_rep, request.symmetry_fingerprint,
                request.corepresentation, request.real_irrep_dimension, request.real_irrep_dimension, &irrep);
            if (rc != AIM_OK) { rc = AIM_ERR_UNSUPPORTED; break; }
            const int32_t dimension = aim_sym_rep_irrep_dim(corep_rep, irrep);
            const int32_t schur = aim_sym_rep_irrep_schur_dim(corep_rep, irrep);
            double central_character = NAN;
            int32_t expected_count = 0;
            rc = aim_sym_rep_character(corep_rep, irrep, result->native.double_group.central_element,
                                       &central_character);
            if (rc == AIM_OK) rc = aim_kr_public_corep_state_count(
                dimension, schur, tr_square, &expected_count);
            if (rc != AIM_OK || dimension != request.real_irrep_dimension || schur != request.schur_dimension ||
                !isfinite(central_character) ||
                fabs(central_character / (double)dimension - (double)tr_square) >
                    100.0 * result->numerical_tolerance ||
                expected_count != request.state_count || request.multiplet_ordinal < 0) {
                rc = AIM_ERR_UNSUPPORTED;
                break;
            }
            double bundle_gap = NAN;
            rc = aim_gasscf_kr_ci_corepresentation_bundle(
                nd, nr, next_root, expected_count, request.multiplet_ordinal, tr_square,
                corep_rep, irrep, &group, det_group_re, det_group_im,
                det_partner, det_phase_re, det_phase_im, hamiltonian_re, hamiltonian_im,
                result->numerical_tolerance, result->degeneracy_tolerance,
                candidate_re, candidate_im, root_partner, root_phase_re, root_phase_im,
                root_energy, root_residual, &bundle_gap);
            if (rc == AIM_OK && isfinite(bundle_gap) &&
                (!isfinite(cutoff_gap) || bundle_gap < cutoff_gap)) cutoff_gap = bundle_gap;
            next_root += expected_count;
        }
        if (rc == AIM_OK && next_root != nr) rc = AIM_ERR_UNSUPPORTED;
    }
    if (rc != AIM_OK) goto certify_cleanup;
    const double cert_tolerance = fmax(100.0 * result->numerical_tolerance,
                                       10.0 * result->residual_tolerance);
    for (int32_t root = 0; root < nr; ++root) {
        if (!isfinite(root_energy[root]) || !isfinite(root_residual[root]) ||
            root_residual[root] > result->residual_tolerance + 100.0 * result->numerical_tolerance) {
            rc = AIM_ERR_PRECISION;
            goto certify_cleanup;
        }
        if (n_corepresentations == 0u && root > 0 &&
            root_energy[root] < root_energy[root - 1] - cert_tolerance) {
            rc = AIM_ERR_PRECISION;
            goto certify_cleanup;
        }
        double overlap_re = 0.0, overlap_im = 0.0;
        for (int32_t det = 0; det < nd; ++det) {
            const size_t ix = (size_t)det * nrs + (size_t)root;
            overlap_re += result->ci_re[ix] * candidate_re[ix] + result->ci_im[ix] * candidate_im[ix];
            overlap_im += result->ci_re[ix] * candidate_im[ix] - result->ci_im[ix] * candidate_re[ix];
        }
        root_overlap[root] = hypot(overlap_re, overlap_im);
        if (!isfinite(root_overlap[root]) || root_overlap[root] > 1.0 + cert_tolerance) {
            rc = AIM_ERR_PRECISION;
            goto certify_cleanup;
        }
        if (root_overlap[root] > 1.0) root_overlap[root] = 1.0;
    }
    if (n_corepresentations == 0u && nd > nr) {
        const double next_energy = root_energy[nr - 1] + cutoff_gap;
        const double gap_scale = fmax(1.0, fmax(fabs(root_energy[nr - 1]), fabs(next_energy)));
        if (!isfinite(cutoff_gap) || cutoff_gap <= result->degeneracy_tolerance * gap_scale) {
            rc = AIM_ERR_UNSUPPORTED;
            goto certify_cleanup;
        }
    }
    double projector_defect = INFINITY, cross_weight_overlap_norm = INFINITY;
    rc = aim_gasscf_kr_ci_bundle_gauge_check(
        nd, nr, weights, result->ci_re, result->ci_im, candidate_re, candidate_im,
        cert_tolerance, &projector_defect, &cross_weight_overlap_norm);
    if (rc != AIM_OK) goto certify_cleanup;
    rc = aim_kr_group_ci_root_representations(
        nd, nr, ng, det_group_re, det_group_im, candidate_re, candidate_im, weights,
        result->numerical_tolerance, root_rep_re, root_rep_im);
    if (rc != AIM_OK) goto certify_cleanup;
    memcpy(result->ci_re, candidate_re, nvec * sizeof(double));
    memcpy(result->ci_im, candidate_im, nvec * sizeof(double));
    memcpy(result->root_time_reverse_partner, root_partner, nrs * sizeof(int32_t));
    memcpy(result->root_time_reverse_phase_re, root_phase_re, nrs * sizeof(double));
    memcpy(result->root_time_reverse_phase_im, root_phase_im, nrs * sizeof(double));
    memcpy(result->root_eigenvalue_hartree, root_energy, nrs * sizeof(double));
    memcpy(result->root_eigen_residual_hartree, root_residual, nrs * sizeof(double));
    memcpy(result->root_follow_overlap, root_overlap, nrs * sizeof(double));
    result->has_root_spectrum_certificate = 1;
    result->has_root_cutoff_gap = n_corepresentations == 0u && nd > nr;
    result->root_cutoff_gap_hartree = result->has_root_cutoff_gap ? cutoff_gap : NAN;
    rc = AIM_OK;
certify_cleanup:
    free(weights); free(h_re); free(h_im); free(g_re); free(g_im);
    free(hamiltonian_re); free(hamiltonian_im); free(candidate_re); free(candidate_im);
    free(det_partner); free(det_phase_re); free(det_phase_im);
    free(root_partner); free(root_phase_re); free(root_phase_im);
    free(root_energy); free(root_residual); free(root_overlap);
    free(group_re); free(group_im); free(native_group_re); free(native_group_im);
    free(det_group_re); free(det_group_im); free(root_rep_re); free(root_rep_im);
    aim_sym_rep_destroy(corep_rep);
    return rc;
}

static void aim_kr_public_contract(
    size_t count,
    const double *op_re,
    const double *op_im,
    const double *rdm_re,
    const double *rdm_im,
    double factor,
    double *sum_re,
    double *sum_im)
{
    for (size_t i = 0u; i < count; ++i)
        aim_kr_public_zadd(factor * op_re[i], factor * op_im[i], rdm_re[i], rdm_im[i], sum_re, sum_im);
}

static void aim_kr_public_density_traces(
    int32_t n_spinors,
    const double *rdm1_re,
    const double *rdm1_im,
    const double *rdm2_re,
    const double *rdm2_im,
    double *trace1_re,
    double *trace1_im,
    double *trace2_re,
    double *trace2_im)
{
    const size_t n = (size_t)n_spinors;
    *trace1_re = 0.0; *trace1_im = 0.0;
    *trace2_re = 0.0; *trace2_im = 0.0;
    for (int32_t p = 0; p < n_spinors; ++p) {
        const size_t ix = aim_kr_public_i2(n, (size_t)p, (size_t)p);
        *trace1_re += rdm1_re[ix];
        *trace1_im += rdm1_im[ix];
        for (int32_t r = 0; r < n_spinors; ++r) {
            const size_t i4 = aim_kr_public_i4(n, (size_t)p, (size_t)r, (size_t)p, (size_t)r);
            *trace2_re += rdm2_re[i4];
            *trace2_im += rdm2_im[i4];
        }
    }
}

static int32_t aim_kr_public_add_state_record(
    aim_rdm_archive *archive,
    size_t state_index,
    const aim_gasscf_state_request *request,
    int32_t corepresentation_index,
    int32_t converged,
    double physical_energy,
    int32_t operator_kind)
{
    aim_rdm_state state;
    memset(&state, 0, sizeof(state));
    state.state_id = request->has_state_id ? request->state_id : (int64_t)state_index;
    state.producer = "AIM";
    state.method = "KR-SA-GASSCF";
    state.has_native_root = converged != 0;
    state.native_root = converged ? request->ordinal : 0;
    state.root_index_base = 0;
    state.root_resolved = converged != 0;
    state.has_ensemble_id = 1;
    state.ensemble_id = 0;
    state.ensemble_label = "native KR-SA-GASSCF state average";
    state.has_ensemble_member = 1;
    state.ensemble_member = 1;
    state.has_multiplicity = 0;
    state.has_spin_projection = 0;
    state.label = NULL;
    state.has_energy = 1;
    state.energy = physical_energy;
    state.has_ensemble_weight = 1;
    state.ensemble_weight = request->raw_weight;
    state.solved = 1;
    state.converged = converged;
    state.selected = request->selected;
    state.data_status = converged
        ? (corepresentation_index >= 0
            ? "certified fixed-GAS finite double-group corepresentation member; exact spin remains unresolved"
            : "certified fixed-GAS sector-local CI ordinal; exact spin and symmetry-sector identity unresolved")
        : (corepresentation_index >= 0
            ? "unconverged requested finite double-group corepresentation member; exact spin remains unresolved"
            : (operator_kind == AIM_KR_GASSCF_DC
                ? "unconverged requested sector-local root; exact spin and symmetry-sector identity unresolved"
                : "unconverged SOC-mixed requested sector-local root; exact spin and symmetry-sector identity unresolved"));
    return aim_rdm_archive_add_state(archive, &state);
}

static int32_t aim_kr_public_add_rdm_record(
    aim_rdm_archive *archive,
    int64_t state_id,
    int64_t record_id,
    int32_t rank,
    int32_t n_spinors,
    int32_t n_electrons,
    const double *real_values,
    const double *imag_values,
    double tolerance)
{
    const uint64_t dimensions[4] = {
        (uint64_t)n_spinors, (uint64_t)n_spinors, (uint64_t)n_spinors, (uint64_t)n_spinors
    };
    const char *species[4] = {"electron", "electron", "electron", "electron"};
    const char *basis[4] = {"KR-PPLUS-OPT", "KR-PPLUS-OPT", "KR-PPLUS-OPT", "KR-PPLUS-OPT"};
    const char *spin[4] = {NULL, NULL, NULL, NULL};
    const size_t n = (size_t)n_spinors;
    const size_t n2 = n * n;
    const size_t n4 = n2 * n2;
    const size_t count = rank == 1 ? n2 : n4;
    double trace_re = 0.0, trace_im = 0.0;
    if (rank == 1) {
        for (int32_t p = 0; p < n_spinors; ++p) {
            const size_t ix = aim_kr_public_i2(n, (size_t)p, (size_t)p);
            trace_re += real_values[ix]; trace_im += imag_values[ix];
        }
    } else {
        for (int32_t p = 0; p < n_spinors; ++p)
            for (int32_t r = 0; r < n_spinors; ++r) {
                const size_t ix = aim_kr_public_i4(n, (size_t)p, (size_t)r, (size_t)p, (size_t)r);
                trace_re += real_values[ix]; trace_im += imag_values[ix];
            }
    }
    const double expected = rank == 1 ? (double)n_electrons : (double)n_electrons * (double)(n_electrons - 1);
    if (!isfinite(trace_re) || !isfinite(trace_im) ||
        fabs(trace_re - expected) > tolerance * fmax(1.0, fabs(expected)) ||
        fabs(trace_im) > tolerance * fmax(1.0, fabs(expected))) return AIM_ERR_PRECISION;
    aim_rdm_record record;
    memset(&record, 0, sizeof(record));
    record.record_id = record_id;
    record.bra_state_id = state_id;
    record.ket_state_id = state_id;
    record.rank = (uint64_t)rank;
    record.n_axes = (size_t)2 * (size_t)rank;
    record.species_by_axis = species;
    record.basis_by_axis = basis;
    record.spin_component_by_axis = spin;
    record.dimensions = dimensions;
    record.value_count = count;
    record.real_values = real_values;
    record.imag_values = imag_values;
    record.density_kind = "KR_CI_UNRELAXED";
    record.normalization = "particle_counting";
    record.basis_scope = "full_positive_energy_span";
    record.representation = "four_component_no_pair_spinor";
    record.index_convention = AIM_RDM_INDEX_CANONICAL_V1;
    record.metric_convention = AIM_RDM_METRIC_ORTHONORMAL_DELTA;
    record.has_trace = 1;
    record.trace_real = trace_re;
    record.trace_imag = trace_im;
    record.has_expected_trace = 1;
    record.expected_trace_real = expected;
    record.expected_trace_imag = 0.0;
    record.trace_tolerance = tolerance;
    record.trace_verified = 1;
    int32_t rc = aim_rdm_archive_add_record(archive, &record);
    if (rc == AIM_OK) {
        const char *species_by_leg[2] = {"electron", "electron"};
        aim_rdm_coverage coverage;
        memset(&coverage, 0, sizeof(coverage));
        coverage.state_id = state_id;
        coverage.rank = (uint64_t)rank;
        coverage.species_count = (size_t)rank;
        coverage.species_by_leg = species_by_leg;
        coverage.density_kind = "KR_CI_UNRELAXED";
        coverage.status = AIM_RDM_COVERAGE_AVAILABLE;
        rc = aim_rdm_archive_add_coverage(archive, &coverage);
    }
    return rc;
}

static int32_t aim_kr_public_build_rdms_and_catalog(aim_kr_gasscf_result *result)
{
    const int32_t n_spinors = result->native.span.n_spinors;
    const int32_t n_states = result->report.ensemble.n_states > (size_t)INT32_MAX
        ? -1 : (int32_t)result->report.ensemble.n_states;
    if (n_spinors < 2 || n_spinors > AIM_KR_PUBLIC_MAX_SPINORS || n_states < 1 ||
        !result->determinants || result->n_determinants < 1) return AIM_ERR_UNSUPPORTED;
    const size_t n = (size_t)n_spinors;
    const size_t n2 = n * n;
    if (n2 > SIZE_MAX / n2 / sizeof(double)) return AIM_ERR_RANGE;
    const size_t n4 = n2 * n2;
    if ((size_t)n_states > SIZE_MAX / (2u * (n2 + n4) * sizeof(double))) return AIM_ERR_RANGE;
    const size_t per_state = 2u * (n2 + n4) * sizeof(double);
    if ((size_t)n_states + 2u > AIM_KR_PUBLIC_RDM_BUDGET_BYTES / per_state) return AIM_ERR_UNSUPPORTED;
    result->state_electronic_energy = (double *)malloc((size_t)n_states * sizeof(double));
    result->state_total_energy = (double *)malloc((size_t)n_states * sizeof(double));
    result->ensemble_rdm1_re = (double *)calloc(n2, sizeof(double));
    result->ensemble_rdm1_im = (double *)calloc(n2, sizeof(double));
    result->ensemble_rdm2_re = (double *)calloc(n4, sizeof(double));
    result->ensemble_rdm2_im = (double *)calloc(n4, sizeof(double));
    double *h_re = (double *)malloc(n2 * sizeof(double));
    double *h_im = (double *)malloc(n2 * sizeof(double));
    double *g_re = (double *)malloc(n4 * sizeof(double));
    double *g_im = (double *)malloc(n4 * sizeof(double));
    double *ci_vector_re = (double *)malloc((size_t)result->n_determinants * sizeof(double));
    double *ci_vector_im = (double *)malloc((size_t)result->n_determinants * sizeof(double));
    double *rdm1_re = (double *)malloc(n2 * sizeof(double));
    double *rdm1_im = (double *)malloc(n2 * sizeof(double));
    double *rdm2_re = (double *)malloc(n4 * sizeof(double));
    double *rdm2_im = (double *)malloc(n4 * sizeof(double));
    double *hamiltonian_re = (double *)malloc((size_t)result->n_determinants * (size_t)result->n_determinants * sizeof(double));
    double *hamiltonian_im = (double *)malloc((size_t)result->n_determinants * (size_t)result->n_determinants * sizeof(double));
    if (!result->state_electronic_energy || !result->state_total_energy || !result->ensemble_rdm1_re ||
        !result->ensemble_rdm1_im || !result->ensemble_rdm2_re || !result->ensemble_rdm2_im ||
        !h_re || !h_im || !g_re || !g_im || !ci_vector_re || !ci_vector_im || !rdm1_re || !rdm1_im ||
        !rdm2_re || !rdm2_im || !hamiltonian_re || !hamiltonian_im) {
        free(h_re); free(h_im); free(g_re); free(g_im); free(ci_vector_re); free(ci_vector_im);
        free(rdm1_re); free(rdm1_im); free(rdm2_re); free(rdm2_im); free(hamiltonian_re); free(hamiltonian_im);
        return AIM_ERR_NOMEM;
    }
    int32_t rc = aim_kr_public_transform_operator(
        n_spinors, result->orbital_unitary_re, result->orbital_unitary_im,
        result->integrals.h_re, result->integrals.h_im, result->integrals.g_re, result->integrals.g_im,
        h_re, h_im, g_re, g_im);
    if (rc == AIM_OK)
        rc = aim_gasscf_kr_ci_build_hamiltonian(
            n_spinors, result->n_determinants, result->determinants, h_re, h_im, g_re, g_im,
            result->numerical_tolerance, hamiltonian_re, hamiltonian_im);
    const double nuclear_repulsion = aim_kr_public_nuclear_repulsion(&result->integrals);
    if (rc == AIM_OK && !isfinite(nuclear_repulsion)) rc = AIM_ERR_PRECISION;
    double weighted_energy = 0.0;
    for (int32_t root = 0; root < n_states && rc == AIM_OK; ++root) {
        double energy_re = 0.0, energy_im = 0.0;
        for (int32_t p = 0; p < result->n_determinants; ++p)
            for (int32_t q = 0; q < result->n_determinants; ++q) {
                const size_t pq = (size_t)p * (size_t)result->n_determinants + (size_t)q;
                const size_t pr = (size_t)p * (size_t)n_states + (size_t)root;
                const size_t qr = (size_t)q * (size_t)n_states + (size_t)root;
                double cr = 0.0, ci = 0.0;
                aim_kr_public_zadd(result->ci_re[pr], -result->ci_im[pr],
                                   hamiltonian_re[pq], hamiltonian_im[pq], &cr, &ci);
                aim_kr_public_zadd(cr, ci, result->ci_re[qr], result->ci_im[qr], &energy_re, &energy_im);
            }
        if (!isfinite(energy_re) || !isfinite(energy_im) || fabs(energy_im) > 1e-8 * fmax(1.0, fabs(energy_re))) {
            rc = AIM_ERR_PRECISION;
            break;
        }
        result->state_electronic_energy[root] = energy_re;
        result->state_total_energy[root] = energy_re + nuclear_repulsion;
        aim_gasscf_state_request request;
        rc = aim_gasscf_ensemble_spec_state_request(result->states, (size_t)root, &request);
        if (rc != AIM_OK) break;
        const double weight = aim_gasscf_ensemble_spec_normalized_weight(result->states, (size_t)root);
        weighted_energy += weight * result->state_total_energy[root];
        rc = aim_kr_public_add_state_record(
            result->rdm_archive, (size_t)root, &request,
            aim_gasscf_ensemble_spec_state_corepresentation_index_internal(result->states, (size_t)root),
            result->report.ensemble.converged,
            result->state_total_energy[root], result->integrals.operator_kind);
    }
    const double energy_scale = fmax(1.0, fabs(result->report.ensemble.aggregate_energy_hartree));
    if (rc == AIM_OK && fabs(weighted_energy - result->report.ensemble.aggregate_energy_hartree) >
        100.0 * result->numerical_tolerance * energy_scale)
        rc = AIM_ERR_PRECISION;
    const aim_rdm_basis_root root_basis = {"KR-PPLUS-NATIVE", (uint64_t)n_spinors};
    const aim_rdm_basis_map orbital_map = {
        "KR-PPLUS-OPT", "KR-PPLUS-NATIVE", -1, (uint64_t)n_spinors, (uint64_t)n_spinors,
        result->orbital_unitary_re, result->orbital_unitary_im, NULL
    };
    if (rc == AIM_OK) rc = aim_rdm_archive_add_basis_root(result->rdm_archive, &root_basis);
    if (rc == AIM_OK) rc = aim_rdm_archive_add_basis_map(result->rdm_archive, &orbital_map);
    for (int32_t root = 0; root < n_states && rc == AIM_OK; ++root) {
        for (int32_t det = 0; det < result->n_determinants; ++det) {
            const size_t source = (size_t)det * (size_t)n_states + (size_t)root;
            ci_vector_re[det] = result->ci_re[source];
            ci_vector_im[det] = result->ci_im[source];
        }
        rc = aim_gasscf_kr_ci_transition_rdm1(
            n_spinors, result->n_determinants, result->determinants,
            ci_vector_re, ci_vector_im, ci_vector_re, ci_vector_im, rdm1_re, rdm1_im);
        if (rc == AIM_OK)
            rc = aim_gasscf_kr_ci_transition_rdm2(
                n_spinors, result->n_determinants, result->determinants,
                ci_vector_re, ci_vector_im, ci_vector_re, ci_vector_im, rdm2_re, rdm2_im);
        if (rc != AIM_OK) break;
        double density_energy_re = 0.0, density_energy_im = 0.0;
        aim_kr_public_contract(n2, h_re, h_im, rdm1_re, rdm1_im, 1.0,
                               &density_energy_re, &density_energy_im);
        aim_kr_public_contract(n4, g_re, g_im, rdm2_re, rdm2_im, 0.25,
                               &density_energy_re, &density_energy_im);
        const double state_energy_scale = fmax(1.0, fabs(result->state_electronic_energy[root]));
        if (!isfinite(density_energy_re) || !isfinite(density_energy_im) ||
            fabs(density_energy_re - result->state_electronic_energy[root]) >
                100.0 * result->numerical_tolerance * state_energy_scale ||
            fabs(density_energy_im) > 100.0 * result->numerical_tolerance * state_energy_scale) {
            rc = AIM_ERR_PRECISION;
            break;
        }
        aim_gasscf_state_request request;
        rc = aim_gasscf_ensemble_spec_state_request(result->states, (size_t)root, &request);
        if (rc != AIM_OK) break;
        const int64_t state_id = request.has_state_id ? request.state_id : (int64_t)root;
        rc = aim_kr_public_add_rdm_record(
            result->rdm_archive, state_id, (int64_t)(2 * (int64_t)root + 1), 1, n_spinors,
            result->n_electrons, rdm1_re, rdm1_im, 100.0 * result->numerical_tolerance);
        if (rc == AIM_OK)
            rc = aim_kr_public_add_rdm_record(
                result->rdm_archive, state_id, (int64_t)(2 * (int64_t)root + 2), 2, n_spinors,
                result->n_electrons, rdm2_re, rdm2_im, 100.0 * result->numerical_tolerance);
        if (rc != AIM_OK) break;
        const double weight = aim_gasscf_ensemble_spec_normalized_weight(result->states, (size_t)root);
        for (size_t ix = 0u; ix < n2; ++ix) {
            result->ensemble_rdm1_re[ix] += weight * rdm1_re[ix];
            result->ensemble_rdm1_im[ix] += weight * rdm1_im[ix];
        }
        for (size_t ix = 0u; ix < n4; ++ix) {
            result->ensemble_rdm2_re[ix] += weight * rdm2_re[ix];
            result->ensemble_rdm2_im[ix] += weight * rdm2_im[ix];
        }
    }
    if (rc == AIM_OK) {
        double trace1_re = 0.0, trace1_im = 0.0, trace2_re = 0.0, trace2_im = 0.0;
        aim_kr_public_density_traces(n_spinors, result->ensemble_rdm1_re, result->ensemble_rdm1_im,
                                     result->ensemble_rdm2_re, result->ensemble_rdm2_im,
                                     &trace1_re, &trace1_im, &trace2_re, &trace2_im);
        const double expected1 = (double)result->n_electrons;
        const double expected2 = expected1 * (expected1 - 1.0);
        const double trace_tolerance = 100.0 * result->numerical_tolerance;
        if (!isfinite(trace1_re) || !isfinite(trace2_re) || !isfinite(trace1_im) || !isfinite(trace2_im) ||
            fabs(trace1_re - expected1) > trace_tolerance * fmax(1.0, expected1) ||
            fabs(trace2_re - expected2) > trace_tolerance * fmax(1.0, expected2) ||
            fabs(trace1_im) > trace_tolerance || fabs(trace2_im) > trace_tolerance)
            rc = AIM_ERR_PRECISION;
    }
    free(h_re); free(h_im); free(g_re); free(g_im); free(ci_vector_re); free(ci_vector_im);
    free(rdm1_re); free(rdm1_im); free(rdm2_re); free(rdm2_im); free(hamiltonian_re); free(hamiltonian_im);
    return rc;
}

aim_kr_gasscf_result *aim_kr_gasscf_from_geometry(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz_bohr,
    const aim_kr_gasscf_spec *spec,
    const aim_gasscf_ensemble_spec *states,
    aim_kr_gasscf_report *report_out)
{
    aim_kr_gasscf_report local_report;
    aim_kr_public_set_failure(&local_report, AIM_ERR_ARG, "invalid native KR-SA-GASSCF request");
    aim_error_detail_clear();
    const size_t n_states = aim_gasscf_ensemble_spec_state_count(states);
    int32_t rc = aim_kr_public_spec_validate(spec, n_states);
    if (rc == AIM_OK) rc = aim_kr_public_request_supported(states);
    if (rc != AIM_OK) {
        aim_kr_public_set_failure(&local_report, rc,
            rc == AIM_ERR_UNSUPPORTED ? aim_kr_public_request_refusal_detail(states) :
                                        "invalid native KR-SA-GASSCF dimensions or settings");
        aim_error_detail_set("%s", local_report.detail);
        if (report_out) *report_out = local_report;
        return NULL;
    }
    double *weights = (double *)malloc(n_states * sizeof(double));
    if (!weights) {
        aim_kr_public_set_failure(&local_report, AIM_ERR_NOMEM, "KR state request allocation failed");
        aim_error_detail_set("%s", local_report.detail);
        if (report_out) *report_out = local_report;
        return NULL;
    }
    for (size_t i = 0u; i < n_states; ++i) {
        aim_gasscf_state_request request;
        rc = aim_gasscf_ensemble_spec_state_request(states, i, &request);
        weights[i] = aim_gasscf_ensemble_spec_normalized_weight(states, i);
        if (rc != AIM_OK) break;
    }
    if (rc != AIM_OK) {
        free(weights);
        aim_kr_public_set_failure(&local_report, rc, "could not read the shared GASSCF state request list");
        aim_error_detail_set("%s", local_report.detail);
        if (report_out) *report_out = local_report;
        return NULL;
    }
    aim_kr_gasscf_result *result = (aim_kr_gasscf_result *)calloc(1u, sizeof(*result));
    if (!result) {
        free(weights);
        aim_kr_public_set_failure(&local_report, AIM_ERR_NOMEM, "KR result allocation failed");
        aim_error_detail_set("%s", local_report.detail);
        if (report_out) *report_out = local_report;
        return NULL;
    }
    result->states = aim_kr_public_clone_state_spec(states);
    result->n_electrons = spec->n_electrons;
    result->n_gas = spec->n_gas;
    result->numerical_tolerance = spec->numerical_tolerance > 0.0 ? spec->numerical_tolerance : 1e-9;
    result->degeneracy_tolerance = spec->degeneracy_tolerance > 0.0 ? spec->degeneracy_tolerance : 1e-8;
    result->residual_tolerance = spec->residual_tolerance > 0.0 ? spec->residual_tolerance : 1e-7;
    result->determinants = (uint64_t *)malloc((size_t)spec->max_determinants * sizeof(uint64_t));
    result->pair_space = (int32_t *)malloc((size_t)spec->n_kramers_pairs * sizeof(int32_t));
    result->orbital_unitary_re = (double *)malloc((size_t)AIM_KR_PUBLIC_MAX_SPINORS *
                                                  (size_t)AIM_KR_PUBLIC_MAX_SPINORS * sizeof(double));
    result->orbital_unitary_im = (double *)malloc((size_t)AIM_KR_PUBLIC_MAX_SPINORS *
                                                  (size_t)AIM_KR_PUBLIC_MAX_SPINORS * sizeof(double));
    result->ci_re = (double *)malloc((size_t)spec->max_determinants * n_states * sizeof(double));
    result->ci_im = (double *)malloc((size_t)spec->max_determinants * n_states * sizeof(double));
    result->root_time_reverse_partner = (int32_t *)malloc(n_states * sizeof(int32_t));
    result->root_time_reverse_phase_re = (double *)malloc(n_states * sizeof(double));
    result->root_time_reverse_phase_im = (double *)malloc(n_states * sizeof(double));
    result->root_eigenvalue_hartree = (double *)malloc(n_states * sizeof(double));
    result->root_eigen_residual_hartree = (double *)malloc(n_states * sizeof(double));
    result->root_follow_overlap = (double *)malloc(n_states * sizeof(double));
    if (!result->states || !result->determinants || !result->pair_space || !result->orbital_unitary_re ||
        !result->orbital_unitary_im || !result->ci_re || !result->ci_im ||
        !result->root_time_reverse_partner || !result->root_time_reverse_phase_re ||
        !result->root_time_reverse_phase_im || !result->root_eigenvalue_hartree ||
        !result->root_eigen_residual_hartree || !result->root_follow_overlap) rc = AIM_ERR_NOMEM;
    if (rc == AIM_OK)
        memcpy(result->pair_space, spec->pair_space, (size_t)spec->n_kramers_pairs * sizeof(int32_t));
    aim_gasscf_kr_operator_spec op_spec;
    aim_kr_public_operator_spec(spec, (int32_t)n_states, &op_spec);
    aim_4c_native_span_options native_options = {
        spec->basis_name, spec->nuclear_zeta, spec->c_light, spec->overlap_relative_cutoff,
        spec->positive_gap_minimum_ha, spec->eigensolver_tolerance
    };
    if (rc != AIM_OK) {
        aim_kr_public_set_failure(&local_report, rc, "KR result and root-map allocation failed");
        aim_error_detail_set("%s", local_report.detail);
        free(weights);
        aim_kr_gasscf_result_destroy(result);
        if (report_out) *report_out = local_report;
        return NULL;
    }
    aim_4c_native_span_certificate certificate;
    aim_4c_spinor_integrals integrals;
    memset(&certificate, 0, sizeof(certificate));
    memset(&integrals, 0, sizeof(integrals));
    aim_gasscf_kr_operator_report op_report;
    memset(&op_report, 0, sizeof(op_report));
    if (rc == AIM_OK)
        rc = aim_gasscf_kr_native_solve(
            ctx, n_atoms, nuclear_charges, atom_xyz_bohr, &native_options, spec->operator_kind,
            spec->n_kramers_pairs, spec->pair_space, &op_spec, states, weights,
            result->determinants, result->orbital_unitary_re, result->orbital_unitary_im,
            result->ci_re, result->ci_im, result->root_time_reverse_partner,
            result->root_time_reverse_phase_re, result->root_time_reverse_phase_im,
            &certificate, &result->native, &integrals, &op_report);
    free(weights);
    if (rc == AIM_OK || (rc == AIM_ERR_CONVERGE && op_report.n_determinants > 0 &&
                         result->native.span.n_spinors > 0 && integrals.n_spinors > 0)) {
        result->integrals = integrals;
        memset(&integrals, 0, sizeof(integrals));
        result->n_determinants = op_report.n_determinants;
        aim_kr_public_copy_certificate(&certificate, &result->native.spatial_group, &result->certificate);
        result->certificate.n_primitives = result->native.span.n_primitives;
        memset(&local_report, 0, sizeof(local_report));
        local_report.ensemble.converged = op_report.converged;
        local_report.ensemble.symmetry_restored =
            result->certificate.symmetry_scope == AIM_KR_GASSCF_FINITE_POINT_GROUP;
        local_report.ensemble.iterations = op_report.iterations;
        local_report.ensemble.n_states = n_states;
        int32_t inactive_pairs = 0, active_pairs = 0;
        for (int32_t pair = 0; pair < spec->n_kramers_pairs; ++pair)
            if (spec->pair_space[pair] == -1) ++inactive_pairs;
        for (int32_t gas = 0; gas < spec->n_gas; ++gas) active_pairs += spec->gas_norb[gas];
        local_report.ensemble.n_inactive = inactive_pairs;
        local_report.ensemble.n_active_orbitals = active_pairs;
        local_report.ensemble.n_active_electrons = spec->n_electrons - 2 * inactive_pairs;
        local_report.ensemble.has_aggregate_energy = op_report.n_determinants > 0;
        local_report.ensemble.aggregate_energy_hartree = local_report.ensemble.has_aggregate_energy
            ? op_report.weighted_energy_ha : NAN;
        local_report.ensemble.has_orbital_objective = op_report.n_determinants > 0;
        local_report.ensemble.orbital_objective_hartree = local_report.ensemble.has_orbital_objective
            ? op_report.weighted_energy_ha : NAN;
        local_report.ensemble.has_orbital_grad_max = op_report.n_determinants > 0;
        local_report.ensemble.orbital_grad_max = local_report.ensemble.has_orbital_grad_max
            ? op_report.joint_gradient_norm : NAN;
        local_report.ensemble.status = rc;
        snprintf(local_report.ensemble.detail, sizeof(local_report.ensemble.detail), "%s", op_report.detail);
        local_report.n_spinors = op_report.n_spinors;
        local_report.n_kramers_pairs = op_report.n_kramers_pairs;
        local_report.n_determinants = op_report.n_determinants;
        local_report.n_double_group_elements = op_report.n_group_elements;
        local_report.operator_kind = spec->operator_kind;
        local_report.kinetic_balance = op_report.kinetic_balance;
        local_report.normalization_verified = op_report.normalization_verified;
        local_report.overlap_defect = op_report.overlap_defect;
        local_report.time_reversal_defect = op_report.time_reversal_defect;
        local_report.joint_gradient_norm = op_report.joint_gradient_norm;
        local_report.ci_stiefel_residual_norm = op_report.ci_stiefel_residual_norm;
        local_report.zero_weight_root_residual_norm = op_report.zero_weight_root_residual_norm;
        local_report.accepted_trust_radius = op_report.accepted_trust_radius;
        local_report.regularization_shift = op_report.regularization_shift;
        memcpy(local_report.spatial_group, result->certificate.spatial_group,
               sizeof(local_report.spatial_group));
        snprintf(local_report.detail, sizeof(local_report.detail), "%s", op_report.detail);
    } else {
        aim_kr_public_set_failure(&local_report, rc,
                                  op_report.detail[0] ? op_report.detail : "native KR-SA-GASSCF failed");
    }
    aim_4c_spinor_integrals_free(&integrals);
    if (rc == AIM_ERR_CONVERGE && (!spec->accept_unconverged || result->n_determinants <= 0)) {
        aim_kr_gasscf_result_destroy(result);
        result = NULL;
    } else if (rc != AIM_OK && rc != AIM_ERR_CONVERGE) {
        aim_kr_gasscf_result_destroy(result);
        result = NULL;
    } else if (result) {
        result->report = local_report;
        if (result->report.ensemble.converged) {
            rc = aim_kr_public_certify_root_bundles(result);
            if (rc != AIM_OK) {
                aim_kr_public_set_failure(
                    &local_report, rc,
                    "final exact CI spectrum failed a requested sector/corepresentation, residual, weighted-projector, or group certificate");
                aim_error_detail_set("%s", local_report.detail);
                aim_kr_gasscf_result_destroy(result);
                result = NULL;
            } else {
                double zero_residual_max = 0.0;
                for (size_t state = 0u; state < n_states; ++state) {
                    if (aim_gasscf_ensemble_spec_normalized_weight(result->states, state) != 0.0) continue;
                    if (result->root_eigen_residual_hartree[state] > zero_residual_max)
                        zero_residual_max = result->root_eigen_residual_hartree[state];
                }
                local_report.zero_weight_root_residual_norm = zero_residual_max;
                result->report.zero_weight_root_residual_norm = zero_residual_max;
            }
        }
        if (result && (rc == AIM_OK || rc == AIM_ERR_CONVERGE)) rc = aim_rdm_archive_create(&result->rdm_archive);
        if (result && rc == AIM_OK) rc = aim_kr_public_build_rdms_and_catalog(result);
        if (result && rc != AIM_OK) {
            aim_kr_public_set_failure(&local_report, rc, "complex KR RDM catalog construction failed");
            aim_error_detail_set("%s", local_report.detail);
            aim_kr_gasscf_result_destroy(result);
            result = NULL;
        }
    }
    local_report.n_geometry_operations = certificate.n_geometry_operations;
    local_report.n_certified_spatial_operations = certificate.n_certified_spatial_operations;
    local_report.symmetry_scope = aim_kr_public_symmetry_scope(&certificate);
    if (result) {
        result->report = local_report;
        aim_error_detail_clear();
    } else {
        aim_error_detail_set("%s", local_report.detail);
    }
    if (report_out) *report_out = local_report;
    return result;
}

void aim_kr_gasscf_result_destroy(aim_kr_gasscf_result *result)
{
    if (!result) return;
    aim_gasscf_ensemble_spec_destroy(result->states);
    aim_4c_native_span_free(&result->native);
    aim_4c_spinor_integrals_free(&result->integrals);
    aim_rdm_archive_destroy(result->rdm_archive);
    free(result->determinants);
    free(result->pair_space);
    free(result->orbital_unitary_re); free(result->orbital_unitary_im);
    free(result->ci_re); free(result->ci_im);
    free(result->root_time_reverse_partner);
    free(result->root_time_reverse_phase_re);
    free(result->root_time_reverse_phase_im);
    free(result->root_eigenvalue_hartree);
    free(result->root_eigen_residual_hartree);
    free(result->root_follow_overlap);
    free(result->state_electronic_energy); free(result->state_total_energy);
    free(result->ensemble_rdm1_re); free(result->ensemble_rdm1_im);
    free(result->ensemble_rdm2_re); free(result->ensemble_rdm2_im);
    free(result);
}

size_t aim_kr_gasscf_result_state_count(const aim_kr_gasscf_result *result)
{
    return result ? aim_gasscf_ensemble_spec_state_count(result->states) : 0u;
}

int32_t aim_kr_gasscf_result_state_request(
    const aim_kr_gasscf_result *result,
    size_t index,
    aim_gasscf_state_request *request_out)
{
    if (!result) return AIM_ERR_ARG;
    return aim_gasscf_ensemble_spec_state_request(result->states, index, request_out);
}

size_t aim_kr_gasscf_result_corepresentation_count(const aim_kr_gasscf_result *result)
{
    return result ? aim_gasscf_ensemble_spec_corepresentation_count_internal(result->states) : 0u;
}

int32_t aim_kr_gasscf_result_corepresentation_request(
    const aim_kr_gasscf_result *result, size_t corepresentation_index,
    aim_kr_gasscf_corepresentation_request *request_out)
{
    if (!result || !request_out) return AIM_ERR_ARG;
    aim_gasscf_corep_request_internal request;
    const int32_t rc = aim_gasscf_ensemble_spec_corepresentation_request_internal(
        result->states, corepresentation_index, &request);
    if (rc != AIM_OK) return rc;
    *request_out = (aim_kr_gasscf_corepresentation_request){
        .has_bundle_id = request.has_bundle_id,
        .bundle_id = request.bundle_id,
        .double_group = request.double_group,
        .symmetry_fingerprint = request.symmetry_fingerprint,
        .corepresentation = request.corepresentation,
        .real_irrep_dimension = request.real_irrep_dimension,
        .schur_dimension = request.schur_dimension,
        .central_character = request.central_character,
        .time_reversal_square = request.time_reversal_square,
        .state_count = request.state_count,
        .multiplet_ordinal = request.multiplet_ordinal,
        .raw_weight = request.raw_weight
    };
    return AIM_OK;
}

int32_t aim_kr_gasscf_result_corepresentation_state_range(
    const aim_kr_gasscf_result *result, size_t corepresentation_index,
    size_t *first_state_out, size_t *state_count_out)
{
    if (!result) return AIM_ERR_ARG;
    return aim_gasscf_ensemble_spec_corepresentation_state_range_internal(
        result->states, corepresentation_index, first_state_out, state_count_out);
}

int32_t aim_kr_gasscf_result_state_corepresentation_index(
    const aim_kr_gasscf_result *result, size_t state_index)
{
    if (!result) return AIM_ERR_ARG;
    if (state_index >= aim_gasscf_ensemble_spec_state_count(result->states)) return AIM_ERR_RANGE;
    return aim_gasscf_ensemble_spec_state_corepresentation_index_internal(result->states, state_index);
}

int32_t aim_kr_gasscf_result_state_info(
    const aim_kr_gasscf_result *result,
    size_t index,
    aim_gasscf_ensemble_state_info *info_out)
{
    if (!result || !info_out) return AIM_ERR_ARG;
    const size_t n_states = aim_gasscf_ensemble_spec_state_count(result->states);
    if (index >= n_states) return AIM_ERR_RANGE;
    aim_gasscf_state_request request;
    int32_t rc = aim_gasscf_ensemble_spec_state_request(result->states, index, &request);
    if (rc != AIM_OK) return rc;
    memset(info_out, 0, sizeof(*info_out));
    info_out->request_index = index;
    info_out->state_id = request.has_state_id ? request.state_id : (int64_t)index;
    info_out->has_multiplicity = 0;
    info_out->multiplicity = 0;
    info_out->requested_symmetry_group = request.symmetry_group;
    info_out->requested_symmetry_fingerprint = request.symmetry_fingerprint;
    info_out->requested_irrep = request.irrep;
    info_out->requested_spin_sector = request.spin_sector;
    info_out->ordinal_kind = request.ordinal_kind;
    info_out->ordinal = request.ordinal;
    info_out->ordinal_index_base = request.ordinal_index_base;
    info_out->has_resolved_sector_ordinal = result->has_root_spectrum_certificate;
    info_out->resolved_sector_ordinal = result->has_root_spectrum_certificate ? request.ordinal : -1;
    info_out->raw_weight = request.raw_weight;
    info_out->normalized_weight = aim_gasscf_ensemble_spec_normalized_weight(result->states, index);
    info_out->selected = request.selected;
    info_out->solved = 1;
    info_out->converged = result->report.ensemble.converged;
    info_out->status = result->report.ensemble.status;
    info_out->has_physical_energy = 1;
    info_out->physical_energy_hartree = result->state_total_energy[index];
    info_out->has_solver_root_value = 1;
    info_out->solver_root_value_hartree = result->state_electronic_energy[index];
    info_out->has_s2_expectation = 0;
    info_out->s2_expectation = NAN;
    info_out->has_root_follow_overlap = result->has_root_spectrum_certificate;
    info_out->root_follow_overlap = result->has_root_spectrum_certificate
        ? result->root_follow_overlap[index] : NAN;
    if (result->has_root_spectrum_certificate &&
        aim_gasscf_ensemble_spec_state_corepresentation_index_internal(result->states, index) >= 0)
        snprintf(info_out->detail, sizeof(info_out->detail),
                 "certified member %lld of exact finite double-group corepresentation bundle; exact spin unresolved",
                 (long long)request.ordinal);
    else if (result->has_root_spectrum_certificate)
        snprintf(info_out->detail, sizeof(info_out->detail),
                 "certified full-GAS sector-local ordinal %lld; exact spin and symmetry-sector labels unresolved",
                 (long long)request.ordinal);
    else if (aim_gasscf_ensemble_spec_state_corepresentation_index_internal(result->states, index) >= 0)
        snprintf(info_out->detail, sizeof(info_out->detail),
                 "unconverged finite double-group corepresentation member; exact spin remains unresolved");
    else
        snprintf(info_out->detail, sizeof(info_out->detail),
                 "unconverged root; requested sector-local ordinal %lld remains unresolved",
                 (long long)request.ordinal);
    return AIM_OK;
}

int32_t aim_kr_gasscf_result_root_certificate(
    const aim_kr_gasscf_result *result,
    size_t index,
    aim_kr_gasscf_root_certificate *certificate_out)
{
    if (!result || !certificate_out) return AIM_ERR_ARG;
    const size_t n_states = aim_gasscf_ensemble_spec_state_count(result->states);
    if (index >= n_states) return AIM_ERR_RANGE;
    memset(certificate_out, 0, sizeof(*certificate_out));
    certificate_out->resolved_sector_ordinal = -1;
    certificate_out->cutoff_gap_hartree = NAN;
    certificate_out->eigenvalue_hartree = NAN;
    certificate_out->eigen_residual_norm_hartree = NAN;
    certificate_out->root_follow_overlap = NAN;
    if (!result->has_root_spectrum_certificate) return AIM_OK;
    aim_gasscf_state_request request;
    int32_t rc = aim_gasscf_ensemble_spec_state_request(result->states, index, &request);
    if (rc != AIM_OK) return rc;
    certificate_out->has_resolved_sector_ordinal = 1;
    certificate_out->resolved_sector_ordinal = request.ordinal;
    certificate_out->has_cutoff_gap = result->has_root_cutoff_gap;
    certificate_out->cutoff_gap_hartree = result->root_cutoff_gap_hartree;
    certificate_out->eigenvalue_hartree = result->root_eigenvalue_hartree[index];
    certificate_out->eigen_residual_norm_hartree = result->root_eigen_residual_hartree[index];
    certificate_out->root_follow_overlap = result->root_follow_overlap[index];
    return AIM_OK;
}

int32_t aim_kr_gasscf_result_report(
    const aim_kr_gasscf_result *result,
    aim_kr_gasscf_report *report_out)
{
    if (!result || !report_out) return AIM_ERR_ARG;
    *report_out = result->report;
    return AIM_OK;
}

int32_t aim_kr_gasscf_result_certificate(
    const aim_kr_gasscf_result *result,
    aim_kr_gasscf_certificate *certificate_out)
{
    if (!result || !certificate_out) return AIM_ERR_ARG;
    *certificate_out = result->certificate;
    return AIM_OK;
}

int32_t aim_kr_gasscf_result_copy_state_time_reverse_map(
    const aim_kr_gasscf_result *result,
    size_t capacity,
    int32_t *partner_out,
    double *phase_real_out,
    double *phase_imag_out)
{
    if (!result) return AIM_ERR_ARG;
    const size_t n_states = aim_gasscf_ensemble_spec_state_count(result->states);
    if (capacity < n_states) return AIM_ERR_RANGE;
    if (!partner_out || !phase_real_out || !phase_imag_out ||
        (const void *)partner_out == (const void *)phase_real_out ||
        (const void *)partner_out == (const void *)phase_imag_out || phase_real_out == phase_imag_out)
        return AIM_ERR_ARG;
    memcpy(partner_out, result->root_time_reverse_partner, n_states * sizeof(int32_t));
    memcpy(phase_real_out, result->root_time_reverse_phase_re, n_states * sizeof(double));
    memcpy(phase_imag_out, result->root_time_reverse_phase_im, n_states * sizeof(double));
    return AIM_OK;
}

int32_t aim_kr_gasscf_result_operator_response(
    const aim_kr_gasscf_result *result,
    const double *dh_real_native,
    const double *dh_imag_native,
    const double *dg_real_native,
    const double *dg_imag_native,
    double response_tolerance,
    size_t orbital_capacity,
    double *orbital_generator_real_out,
    double *orbital_generator_imag_out,
    size_t ci_capacity,
    double *ci_response_real_out,
    double *ci_response_imag_out,
    aim_kr_gasscf_response_report *report_out)
{
    if (!report_out) return AIM_ERR_ARG;
    memset(report_out, 0, sizeof(*report_out));
    report_out->status = AIM_ERR_ARG;
    report_out->full_double_group_preserved = 0;
    report_out->gradient_rhs_norm = NAN;
    report_out->linear_residual_norm = NAN;
    report_out->zero_root_linear_response_residual_norm = NAN;
    report_out->electronic_energy_derivative_hartree = NAN;
    if (!result || !dh_real_native || !dh_imag_native || !dg_real_native || !dg_imag_native ||
        !isfinite(response_tolerance)) {
        snprintf(report_out->detail, sizeof(report_out->detail), "%s", "invalid KR operator-response input");
        return report_out->status;
    }
    if (!result->report.ensemble.converged) {
        report_out->status = AIM_ERR_UNSUPPORTED;
        snprintf(report_out->detail, sizeof(report_out->detail), "%s",
                 "analytic KR response requires a converged field-free stationary result");
        return report_out->status;
    }
    const int32_t n = result->certificate.n_spinors;
    const int32_t nd = result->n_determinants;
    const int32_t n_states = (int32_t)aim_gasscf_ensemble_spec_state_count(result->states);
    const int32_t n_group = result->native.double_group.n_elements;
    int32_t response_n_group = n_group;
    int32_t identity_product = 0;
    int32_t full_double_group_preserved = 1;
    if (n < 2 || n > AIM_KR_PUBLIC_MAX_SPINORS || nd < 1 || nd > AIM_KR_PUBLIC_MAX_DETERMINANTS ||
        n_states < 1 || n_states > nd || n_group < 1 || !result->determinants || !result->pair_space ||
        !result->root_time_reverse_partner || !result->root_time_reverse_phase_re ||
        !result->root_time_reverse_phase_im) {
        report_out->status = AIM_ERR_UNSUPPORTED;
        snprintf(report_out->detail, sizeof(report_out->detail), "%s", "stored KR result lacks a bounded response certificate");
        return report_out->status;
    }
    const size_t ns = (size_t)n, nds = (size_t)nd, nrs = (size_t)n_states;
    const size_t n2 = ns * ns, n4 = n2 * n2, nvec = nds * nrs;
    report_out->orbital_generator_count = n2;
    report_out->ci_coefficient_count = nvec;
    if (orbital_capacity < n2 || ci_capacity < nvec) {
        report_out->status = AIM_ERR_RANGE;
        snprintf(report_out->detail, sizeof(report_out->detail), "%s", "KR response output capacity is too small");
        return report_out->status;
    }
    if (!orbital_generator_real_out || !orbital_generator_imag_out ||
        !ci_response_real_out || !ci_response_imag_out ||
        orbital_generator_real_out == orbital_generator_imag_out || ci_response_real_out == ci_response_imag_out ||
        orbital_generator_real_out == ci_response_real_out || orbital_generator_real_out == ci_response_imag_out ||
        orbital_generator_imag_out == ci_response_real_out || orbital_generator_imag_out == ci_response_imag_out) {
        snprintf(report_out->detail, sizeof(report_out->detail), "%s", "KR response output arrays are null or alias");
        return report_out->status;
    }
    const double tolerance = response_tolerance > 0.0 ? response_tolerance : result->numerical_tolerance;
    if (!isfinite(tolerance) || !(tolerance > 0.0)) {
        snprintf(report_out->detail, sizeof(report_out->detail), "%s", "invalid KR response tolerance");
        return report_out->status;
    }
    if ((size_t)n_group > SIZE_MAX / n2 / sizeof(double) || n4 > SIZE_MAX / sizeof(double) ||
        n2 > SIZE_MAX / n2 / sizeof(double) || nvec > SIZE_MAX / sizeof(double)) {
        report_out->status = AIM_ERR_RANGE;
        snprintf(report_out->detail, sizeof(report_out->detail), "%s", "KR response dimensions overflow addressable memory");
        return report_out->status;
    }
    const size_t group_count = (size_t)n_group * n2;
    if (nrs > SIZE_MAX / nrs / (size_t)n_group / sizeof(double)) {
        report_out->status = AIM_ERR_RANGE;
        snprintf(report_out->detail, sizeof(report_out->detail), "%s", "KR response root-representation dimensions overflow addressable memory");
        return report_out->status;
    }
    const size_t root_group_count = (size_t)n_group * nrs * nrs;
    double *h_re = (double *)malloc(n2 * sizeof(double));
    double *h_im = (double *)malloc(n2 * sizeof(double));
    double *g_re = (double *)malloc(n4 * sizeof(double));
    double *g_im = (double *)malloc(n4 * sizeof(double));
    double *dh_re = (double *)malloc(n2 * sizeof(double));
    double *dh_im = (double *)malloc(n2 * sizeof(double));
    double *dg_re = (double *)malloc(n4 * sizeof(double));
    double *dg_im = (double *)malloc(n4 * sizeof(double));
    double *orbital_dh_re = (double *)malloc(n2 * sizeof(double));
    double *orbital_dh_im = (double *)malloc(n2 * sizeof(double));
    double *orbital_dg_re = (double *)malloc(n4 * sizeof(double));
    double *orbital_dg_im = (double *)malloc(n4 * sizeof(double));
    double *external_delta_h_re = (double *)malloc(nds * nds * sizeof(double));
    double *external_delta_h_im = (double *)malloc(nds * nds * sizeof(double));
    double *orbital_delta_h_re = (double *)malloc(nds * nds * sizeof(double));
    double *orbital_delta_h_im = (double *)malloc(nds * nds * sizeof(double));
    double *ci_hamiltonian_re = (double *)malloc(nds * nds * sizeof(double));
    double *ci_hamiltonian_im = (double *)malloc(nds * nds * sizeof(double));
    double *zero_response_re = (double *)calloc(nvec, sizeof(double));
    double *zero_response_im = (double *)calloc(nvec, sizeof(double));
    double *group_re = (double *)malloc(group_count * sizeof(double));
    double *group_im = (double *)malloc(group_count * sizeof(double));
    double *root_group_re = (double *)malloc(root_group_count * sizeof(double));
    double *root_group_im = (double *)malloc(root_group_count * sizeof(double));
    double *native_group_re = (double *)malloc(n2 * sizeof(double));
    double *native_group_im = (double *)malloc(n2 * sizeof(double));
    double *orbital_basis_re = (double *)malloc(n4 * sizeof(double));
    double *orbital_basis_im = (double *)malloc(n4 * sizeof(double));
    int32_t *space_by_spinor = (int32_t *)malloc(ns * sizeof(int32_t));
    double *orbital_coordinates = (double *)calloc(n2, sizeof(double));
    double *generator_re = (double *)calloc(n2, sizeof(double));
    double *generator_im = (double *)calloc(n2, sizeof(double));
    double *ci_response_re = (double *)calloc(nvec, sizeof(double));
    double *ci_response_im = (double *)calloc(nvec, sizeof(double));
    int32_t *det_partner = (int32_t *)malloc(nds * sizeof(int32_t));
    double *det_phase_re = (double *)malloc(nds * sizeof(double));
    double *det_phase_im = (double *)malloc(nds * sizeof(double));
    double *weights = (double *)malloc(nrs * sizeof(double));
    double *det_group_re = NULL, *det_group_im = NULL;
    double *ci_tangent_re = NULL, *ci_tangent_im = NULL;
    int32_t n_orbital = 0, n_ci_tangents = 0;
    int32_t rc = AIM_ERR_NOMEM;
    if (!h_re || !h_im || !g_re || !g_im || !dh_re || !dh_im || !dg_re || !dg_im ||
        !orbital_dh_re || !orbital_dh_im || !orbital_dg_re || !orbital_dg_im ||
        !external_delta_h_re || !external_delta_h_im || !orbital_delta_h_re || !orbital_delta_h_im ||
        !ci_hamiltonian_re || !ci_hamiltonian_im ||
        !zero_response_re || !zero_response_im ||
        !group_re || !group_im || !root_group_re || !root_group_im || !native_group_re || !native_group_im ||
        !orbital_basis_re || !orbital_basis_im || !space_by_spinor || !orbital_coordinates ||
        !generator_re || !generator_im || !ci_response_re || !ci_response_im ||
        !det_partner || !det_phase_re || !det_phase_im || !weights) goto response_cleanup;
    rc = aim_kr_public_transform_operator(
        n, result->orbital_unitary_re, result->orbital_unitary_im,
        result->integrals.h_re, result->integrals.h_im, result->integrals.g_re, result->integrals.g_im,
        h_re, h_im, g_re, g_im);
    if (rc != AIM_OK) goto response_cleanup;
    rc = aim_kr_public_transform_operator(
        n, result->orbital_unitary_re, result->orbital_unitary_im,
        dh_real_native, dh_imag_native, dg_real_native, dg_imag_native,
        dh_re, dh_im, dg_re, dg_im);
    if (rc != AIM_OK) goto response_cleanup;
    for (int32_t element = 0; element < n_group; ++element) {
        double leakage = INFINITY;
        rc = aim_4c_native_span_double_group_matrix(
            &result->native, element, native_group_re, native_group_im, &leakage);
        if (rc != AIM_OK || !isfinite(leakage) ||
            leakage > result->integrals.normalization_tolerance * 16.0) {
            rc = rc == AIM_OK ? AIM_ERR_UNSUPPORTED : rc;
            goto response_cleanup;
        }
        aim_kr_public_transform_matrix(
            n, result->orbital_unitary_re, result->orbital_unitary_im,
            native_group_re, native_group_im,
            group_re + (size_t)element * n2, group_im + (size_t)element * n2);
    }
    rc = aim_gasscf_kr_ci_build_time_reverse_map(
        n, nd, result->determinants, result->native.time_reverse_partner,
        result->native.time_reverse_phase_re, result->native.time_reverse_phase_im,
        det_partner, det_phase_re, det_phase_im);
    if (rc != AIM_OK) goto response_cleanup;
    rc = aim_kr_group_build_determinant_actions(
        n, nd, result->determinants,
        &(aim_gasscf_kr_group_action){
            n_group, result->native.double_group.product, group_re, group_im
        }, result->n_electrons, tolerance, &det_group_re, &det_group_im);
    if (rc != AIM_OK) goto response_cleanup;
    rc = aim_gasscf_kr_ci_build_hamiltonian(
        n, nd, result->determinants, dh_re, dh_im, dg_re, dg_im, tolerance,
        external_delta_h_re, external_delta_h_im);
    if (rc != AIM_OK) goto response_cleanup;
    const double group_derivative_defect = aim_kr_public_group_operator_defect(
        n, n_group, group_re, group_im, dh_re, dh_im, dg_re, dg_im);
    const double group_derivative_scale = fmax(1.0,
        fmax(aim_kr_public_max_abs(n2, dh_re, dh_im), aim_kr_public_max_abs(n4, dg_re, dg_im)));
    if (!isfinite(group_derivative_defect)) {
        rc = AIM_ERR_PRECISION;
        goto response_cleanup;
    }
    if (group_derivative_defect > 32.0 * tolerance * group_derivative_scale * (double)(n + 1)) {
        full_double_group_preserved = 0;
        response_n_group = 1;
        memset(group_re, 0, n2 * sizeof(double));
        memset(group_im, 0, n2 * sizeof(double));
        for (int32_t p = 0; p < n; ++p) group_re[(size_t)p * ns + (size_t)p] = 1.0;
        memset(det_group_re, 0, nds * nds * sizeof(double));
        memset(det_group_im, 0, nds * nds * sizeof(double));
        for (int32_t determinant = 0; determinant < nd; ++determinant)
            det_group_re[(size_t)determinant * nds + (size_t)determinant] = 1.0;
    }
    report_out->full_double_group_preserved = full_double_group_preserved;
    const aim_gasscf_kr_group_action group = {
        response_n_group,
        full_double_group_preserved ? result->native.double_group.product : &identity_product,
        group_re, group_im
    };
    int32_t pair = 0;
    for (int32_t p = 0; p < n; ++p) space_by_spinor[p] = result->n_gas;
    for (int32_t p = 0; p < n; ++p) {
        const int32_t q = result->native.time_reverse_partner[p];
        if (q < 0 || q >= n || result->native.time_reverse_partner[q] != p || q == p) {
            rc = AIM_ERR_UNSUPPORTED;
            goto response_cleanup;
        }
        if (q > p) {
            if (pair >= result->certificate.n_kramers_pairs) {
                rc = AIM_ERR_PRECISION;
                goto response_cleanup;
            }
            space_by_spinor[p] = result->pair_space[pair];
            space_by_spinor[q] = result->pair_space[pair];
            ++pair;
        }
    }
    if (pair != result->certificate.n_kramers_pairs) {
        rc = AIM_ERR_PRECISION;
        goto response_cleanup;
    }
    rc = aim_gasscf_kr_build_orbital_tangent_basis(
        n, result->native.time_reverse_partner, result->native.time_reverse_phase_re,
        result->native.time_reverse_phase_im, space_by_spinor, (int32_t)n2, tolerance,
        orbital_basis_re, orbital_basis_im, &n_orbital);
    if (rc != AIM_OK) goto response_cleanup;
    rc = aim_kr_group_project_orbital_basis(
        n, &group, n_orbital, orbital_basis_re, orbital_basis_im, (int32_t)n2,
        result->native.time_reverse_partner, result->native.time_reverse_phase_re,
        result->native.time_reverse_phase_im, tolerance,
        orbital_basis_re, orbital_basis_im, &n_orbital);
    if (rc != AIM_OK || n_orbital >= 512) {
        rc = rc == AIM_OK ? AIM_ERR_UNSUPPORTED : rc;
        goto response_cleanup;
    }
    for (int32_t root = 0; root < n_states; ++root)
        weights[root] = aim_gasscf_ensemble_spec_normalized_weight(result->states, (size_t)root);
    rc = aim_kr_group_ci_root_representations(
        nd, n_states, response_n_group, det_group_re, det_group_im,
        result->ci_re, result->ci_im, weights, tolerance, root_group_re, root_group_im);
    if (rc != AIM_OK) goto response_cleanup;
    const size_t bytes_per_ci_tangent = 2u * nvec * sizeof(double);
    int32_t max_ci_tangents = 512 - n_orbital;
    if (bytes_per_ci_tangent > 0u && (size_t)max_ci_tangents > (size_t)(64u * 1024u * 1024u) / bytes_per_ci_tangent)
        max_ci_tangents = (int32_t)((size_t)(64u * 1024u * 1024u) / bytes_per_ci_tangent);
    if (max_ci_tangents < 1) {
        rc = AIM_ERR_RANGE;
        goto response_cleanup;
    }
    const size_t ci_tangent_count = (size_t)max_ci_tangents * nvec;
    ci_tangent_re = (double *)malloc(ci_tangent_count * sizeof(double));
    ci_tangent_im = (double *)malloc(ci_tangent_count * sizeof(double));
    if (!ci_tangent_re || !ci_tangent_im) {
        rc = AIM_ERR_NOMEM;
        goto response_cleanup;
    }
    for (int32_t root = 0; root < n_states; ++root)
        if (weights[root] == 0.0) ++report_out->n_zero_weight_cp_roots;
    rc = aim_kr_group_ci_tangent_basis(
        nd, n_states, (result->n_electrons & 1) ? -1 : 1,
        det_partner, det_phase_re, det_phase_im,
        result->root_time_reverse_partner, result->root_time_reverse_phase_re,
        result->root_time_reverse_phase_im, response_n_group, det_group_re, det_group_im,
        weights, result->ci_re, result->ci_im, max_ci_tangents, tolerance,
        ci_tangent_re, ci_tangent_im, &n_ci_tangents);
    if (rc != AIM_OK) goto response_cleanup;
    report_out->n_orbital_coordinates = n_orbital;
    report_out->n_ci_tangents = n_ci_tangents;
    if (n_orbital + n_ci_tangents == 0 && report_out->n_zero_weight_cp_roots == 0) {
        rc = AIM_ERR_UNSUPPORTED;
        goto response_cleanup;
    } else if (n_orbital + n_ci_tangents > 0) {
        double rhs_norm = NAN, linear_residual = NAN;
        rc = aim_gasscf_kr_joint_response_from_operator(
            n, nd, n_states, n_orbital, n_ci_tangents,
            result->native.time_reverse_partner, result->native.time_reverse_phase_re,
            result->native.time_reverse_phase_im, result->determinants,
            h_re, h_im, g_re, g_im, dh_re, dh_im, dg_re, dg_im,
            orbital_basis_re, orbital_basis_im,
            result->root_time_reverse_partner, result->root_time_reverse_phase_re,
            result->root_time_reverse_phase_im, result->ci_re, result->ci_im, weights,
            ci_tangent_re, ci_tangent_im, &group,
            result->degeneracy_tolerance, tolerance,
            orbital_coordinates, n_ci_tangents > 0 ? ci_response_re : NULL,
            n_ci_tangents > 0 ? ci_response_im : NULL, &rhs_norm, &linear_residual);
        if (rc == AIM_OK) {
            for (int32_t coordinate = 0; coordinate < n_orbital; ++coordinate) {
                const size_t offset = (size_t)coordinate * n2;
                for (size_t ix = 0u; ix < n2; ++ix) {
                    generator_re[ix] += orbital_coordinates[coordinate] * orbital_basis_re[offset + ix];
                    generator_im[ix] += orbital_coordinates[coordinate] * orbital_basis_im[offset + ix];
                }
            }
            report_out->gradient_rhs_norm = rhs_norm;
            report_out->linear_residual_norm = linear_residual;
        }
        if (rc != AIM_OK) goto response_cleanup;
    } else {
        report_out->gradient_rhs_norm = 0.0;
        report_out->linear_residual_norm = 0.0;
    }
    if (n_ci_tangents == 0) {
        memset(ci_response_re, 0, nvec * sizeof(double));
        memset(ci_response_im, 0, nvec * sizeof(double));
    }
    rc = aim_gasscf_kr_ci_build_hamiltonian(
        n, nd, result->determinants, h_re, h_im, g_re, g_im, tolerance,
        ci_hamiltonian_re, ci_hamiltonian_im);
    if (rc != AIM_OK) goto response_cleanup;
    rc = aim_gasscf_kr_operator_direction(
        n, result->native.time_reverse_partner, result->native.time_reverse_phase_re,
        result->native.time_reverse_phase_im, h_re, h_im, g_re, g_im,
        generator_re, generator_im, tolerance, orbital_dh_re, orbital_dh_im,
        orbital_dg_re, orbital_dg_im);
    if (rc != AIM_OK) goto response_cleanup;
    rc = aim_gasscf_kr_ci_build_hamiltonian(
        n, nd, result->determinants, orbital_dh_re, orbital_dh_im,
        orbital_dg_re, orbital_dg_im, tolerance, orbital_delta_h_re, orbital_delta_h_im);
    if (rc != AIM_OK) goto response_cleanup;
    for (size_t ix = 0u; ix < nds * nds; ++ix) {
        external_delta_h_re[ix] += orbital_delta_h_re[ix];
        external_delta_h_im[ix] += orbital_delta_h_im[ix];
    }
    rc = aim_gasscf_kr_ci_zero_weight_cp(
        nd, n_states, ci_hamiltonian_re, ci_hamiltonian_im,
        external_delta_h_re, external_delta_h_im,
        result->ci_re, result->ci_im, ci_response_re, ci_response_im, weights,
        result->degeneracy_tolerance, tolerance,
        zero_response_re, zero_response_im,
        &report_out->zero_root_linear_response_residual_norm);
    if (rc != AIM_OK) goto response_cleanup;
    for (size_t ix = 0u; ix < nvec; ++ix) {
        ci_response_re[ix] += zero_response_re[ix];
        ci_response_im[ix] += zero_response_im[ix];
    }
    if (aim_kr_public_ci_time_reverse_defect(
            nd, n_states, ci_response_re, ci_response_im,
            det_partner, det_phase_re, det_phase_im,
            result->root_time_reverse_partner, result->root_time_reverse_phase_re,
            result->root_time_reverse_phase_im) > tolerance ||
        aim_kr_public_group_ci_tangent_validate(
            nd, n_states, response_n_group, det_group_re, det_group_im,
            root_group_re, root_group_im, ci_response_re, ci_response_im, tolerance) != AIM_OK) {
        rc = AIM_ERR_UNSUPPORTED;
        goto response_cleanup;
    }
    const double zero_response_bound = 64.0 * tolerance * (double)(nd + 1u) *
        fmax(1.0, aim_kr_public_max_abs(nds * nds, external_delta_h_re, external_delta_h_im));
    if (!isfinite(report_out->zero_root_linear_response_residual_norm) ||
        report_out->zero_root_linear_response_residual_norm > zero_response_bound) {
        rc = AIM_ERR_UNSUPPORTED;
        goto response_cleanup;
    }
    double energy_derivative_re = 0.0, energy_derivative_im = 0.0;
    aim_kr_public_contract(n2, dh_re, dh_im, result->ensemble_rdm1_re, result->ensemble_rdm1_im,
                           1.0, &energy_derivative_re, &energy_derivative_im);
    aim_kr_public_contract(n4, dg_re, dg_im, result->ensemble_rdm2_re, result->ensemble_rdm2_im,
                           0.25, &energy_derivative_re, &energy_derivative_im);
    if (!isfinite(energy_derivative_re) || !isfinite(energy_derivative_im) ||
        fabs(energy_derivative_im) > tolerance * fmax(1.0, fabs(energy_derivative_re))) {
        rc = AIM_ERR_PRECISION;
        goto response_cleanup;
    }
    report_out->electronic_energy_derivative_hartree = energy_derivative_re;
    memcpy(orbital_generator_real_out, generator_re, n2 * sizeof(double));
    memcpy(orbital_generator_imag_out, generator_im, n2 * sizeof(double));
    memcpy(ci_response_real_out, ci_response_re, nvec * sizeof(double));
    memcpy(ci_response_imag_out, ci_response_im, nvec * sizeof(double));
    rc = AIM_OK;

response_cleanup:
    free(h_re); free(h_im); free(g_re); free(g_im);
    free(dh_re); free(dh_im); free(dg_re); free(dg_im);
    free(orbital_dh_re); free(orbital_dh_im); free(orbital_dg_re); free(orbital_dg_im);
    free(external_delta_h_re); free(external_delta_h_im);
    free(orbital_delta_h_re); free(orbital_delta_h_im);
    free(ci_hamiltonian_re); free(ci_hamiltonian_im);
    free(zero_response_re); free(zero_response_im);
    free(group_re); free(group_im); free(native_group_re); free(native_group_im);
    free(root_group_re); free(root_group_im);
    free(orbital_basis_re); free(orbital_basis_im); free(space_by_spinor);
    free(orbital_coordinates); free(generator_re); free(generator_im);
    free(ci_response_re); free(ci_response_im);
    free(det_partner); free(det_phase_re); free(det_phase_im);
    free(weights);
    free(det_group_re); free(det_group_im); free(ci_tangent_re); free(ci_tangent_im);
    report_out->status = rc;
    if (rc == AIM_OK) {
        snprintf(report_out->detail, sizeof(report_out->detail), "%s",
                 full_double_group_preserved
                     ? "analytic fixed-span KR response solved in the T-even full-group commutant tangent"
                     : "analytic fixed-span KR response solved in the full T-even tangent for a spatial-symmetry-breaking perturbation");
        aim_error_detail_clear();
    } else {
        snprintf(report_out->detail, sizeof(report_out->detail), "%s",
                 "analytic fixed-span KR operator response failed time-reversal, root, stationarity or Hessian validation");
        aim_error_detail_set("%s", report_out->detail);
    }
    return rc;
}

const aim_rdm_archive *aim_kr_gasscf_result_rdm_archive(const aim_kr_gasscf_result *result)
{
    return result ? result->rdm_archive : NULL;
}

int32_t aim_kr_gasscf_result_copy_ensemble_rdm(
    const aim_kr_gasscf_result *result,
    int32_t rank,
    size_t capacity,
    double *real_out,
    double *imag_out,
    size_t *value_count_out)
{
    if (!result || !value_count_out || (rank != 1 && rank != 2)) return AIM_ERR_ARG;
    const size_t n = (size_t)result->certificate.n_spinors;
    const size_t n2 = n * n;
    const size_t count = rank == 1 ? n2 : n2 * n2;
    *value_count_out = count;
    if (capacity < count) return AIM_ERR_RANGE;
    if (!real_out || !imag_out || real_out == imag_out) return AIM_ERR_ARG;
    if (rank == 1) {
        memcpy(real_out, result->ensemble_rdm1_re, count * sizeof(double));
        memcpy(imag_out, result->ensemble_rdm1_im, count * sizeof(double));
    } else {
        memcpy(real_out, result->ensemble_rdm2_re, count * sizeof(double));
        memcpy(imag_out, result->ensemble_rdm2_im, count * sizeof(double));
    }
    return AIM_OK;
}

int32_t aim_kr_gasscf_result_copy_spinor_basis(
    const aim_kr_gasscf_result *result,
    size_t atom_capacity,
    double *nuclear_charges_out,
    double *nuclear_zeta_out,
    double *atom_xyz_bohr_out,
    size_t primitive_capacity,
    aim_kr_spinor_primitive *primitives_out,
    size_t coefficient_capacity,
    double *coefficient_real_out,
    double *coefficient_imag_out,
    size_t spinor_capacity,
    int32_t *time_reverse_partner_out,
    double *time_reverse_phase_real_out,
    double *time_reverse_phase_imag_out)
{
    if (!result) return AIM_ERR_ARG;
    const size_t n_atoms = (size_t)result->integrals.n_atoms;
    const size_t n_primitives = (size_t)result->native.span.n_primitives;
    const size_t n_spinors = (size_t)result->native.span.n_spinors;
    if (n_spinors == 0u) return AIM_ERR_PRECISION;
    if (n_primitives > SIZE_MAX / 4u / n_spinors) return AIM_ERR_RANGE;
    const size_t coefficient_count = n_primitives * 4u * n_spinors;
    if (atom_capacity < n_atoms || primitive_capacity < n_primitives ||
        coefficient_capacity < coefficient_count || spinor_capacity < n_spinors) return AIM_ERR_RANGE;
    if ((n_atoms && (!nuclear_charges_out || !nuclear_zeta_out || !atom_xyz_bohr_out)) ||
        (n_primitives && !primitives_out) || (coefficient_count && (!coefficient_real_out || !coefficient_imag_out)) ||
        (n_spinors && (!time_reverse_partner_out || !time_reverse_phase_real_out || !time_reverse_phase_imag_out)) ||
        coefficient_real_out == coefficient_imag_out || time_reverse_phase_real_out == time_reverse_phase_imag_out)
        return AIM_ERR_ARG;
    for (size_t atom = 0u; atom < n_atoms; ++atom) {
        nuclear_charges_out[atom] = result->integrals.atomic_Z[atom];
        nuclear_zeta_out[atom] = result->integrals.nuclear_zeta ? result->integrals.nuclear_zeta[atom] : 0.0;
        for (size_t axis = 0u; axis < 3u; ++axis)
            atom_xyz_bohr_out[3u * atom + axis] = result->integrals.atom_xyz[3u * atom + axis];
    }
    for (size_t primitive = 0u; primitive < n_primitives; ++primitive) {
        const aim_prim_term *source = &result->native.terms[primitive];
        memcpy(primitives_out[primitive].center, source->center, sizeof(source->center));
        primitives_out[primitive].exponent = source->alpha;
        primitives_out[primitive].weight = source->weight;
        memcpy(primitives_out[primitive].powers, source->exp_xyz, sizeof(source->exp_xyz));
    }
    for (size_t primitive = 0u; primitive < n_primitives; ++primitive)
        for (size_t component = 0u; component < 4u; ++component)
            for (size_t p = 0u; p < n_spinors; ++p) {
                double rr = 0.0, ri = 0.0;
                for (size_t q = 0u; q < n_spinors; ++q) {
                    const size_t source = (primitive * 4u + component) * n_spinors + q;
                    const size_t rotation = q * n_spinors + p;
                    aim_kr_public_zadd(result->native.span.coefficient_re[source],
                                       result->native.span.coefficient_im[source],
                                       result->orbital_unitary_re[rotation],
                                       result->orbital_unitary_im[rotation], &rr, &ri);
                }
                const size_t target = (primitive * 4u + component) * n_spinors + p;
                coefficient_real_out[target] = rr;
                coefficient_imag_out[target] = ri;
            }
    memcpy(time_reverse_partner_out, result->native.time_reverse_partner, n_spinors * sizeof(int32_t));
    memcpy(time_reverse_phase_real_out, result->native.time_reverse_phase_re, n_spinors * sizeof(double));
    memcpy(time_reverse_phase_imag_out, result->native.time_reverse_phase_im, n_spinors * sizeof(double));
    return AIM_OK;
}
