/*
 * aim_atomic_spectrum.c — State-resolved atomic transitions and SOS response
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"
#include "aim/atomic_spectrum.h"
#include "aim/constants.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

typedef struct aim_atomic_spectrum_state_internal {
    aim_atomic_spectrum_state info;
    aim_atomic_term term;
    uint64_t dimension;
    int32_t has_position_moments;
    double position_r2;
    double position_q_real[5];
    double position_q_imag[5];
} aim_atomic_spectrum_state_internal;

typedef struct aim_atomic_spectrum_multiplet_internal {
    int64_t multiplet_id;
    aim_atomic_term term;
    uint64_t dimension;
    size_t n_members;
} aim_atomic_spectrum_multiplet_internal;

typedef struct aim_atomic_spectrum_operator_internal {
    char *operator_id;
    char *units;
    char *basis_id;
    int32_t kind;
    int32_t rank;
    int32_t parity;
    uint64_t n_basis;
    const aim_atomic_operator_component *component[5];
} aim_atomic_spectrum_operator_internal;

typedef struct aim_atomic_spectrum_transition_key {
    size_t operator_index;
    int64_t initial_state_id;
    int64_t final_state_id;
    size_t transition_index;
} aim_atomic_spectrum_transition_key;

struct aim_atomic_spectrum {
    aim_atomic_spectrum_state_internal *states;
    size_t n_states;
    aim_atomic_spectrum_multiplet_internal *multiplets;
    size_t n_multiplets;
    aim_atomic_spectrum_operator_internal *operators;
    size_t n_operators;
    aim_atomic_transition_info *transitions;
    size_t n_transitions;
    size_t transition_capacity;
    double energy_tolerance_hartree;
    double operator_tolerance;
    int64_t *initial_multiplet_filter;
    size_t n_initial_multiplet_filter;
    int32_t state_space_kind;
    uint64_t solver_state_space_dimension;
    uint64_t pair_rdm_workspace_bytes;
    char *solver_id;
    char *method_id;
    char *hamiltonian_id;
    char *basis_id;
    char *rdm_basis_scope;
    int32_t has_native_atomic_provenance;
    int32_t atomic_number;
    int32_t n_electrons;
    int32_t mass_number;
    double nuclear_mass_me;
    double nuclear_mass_uncertainty_me;
    double nuclear_mass_systematic_rms_me;
    uint32_t nuclear_mass_flags;
    char *nuclear_mass_source;
    int32_t n_spin_orbitals;
    int32_t n_determinants;
    int32_t gas_restricted;
    int32_t n_gas;
    int32_t *gas_norb;
    int32_t *gas_cum_min;
    int32_t *gas_cum_max;
    uint64_t parent_fci_dimension;
    double overlap_min_ratio;
    double overlap_defect;
    double scalar_defect;
    double reconstruction_defect;
    double identity_defect;
    int32_t has_basis_descriptor;
    aim_wfn_basis_shells basis;
    int32_t *basis_center_index;
    int32_t *basis_angular_momentum;
    int32_t *basis_is_cartesian;
    int32_t *basis_group_index;
    int32_t *basis_coefficients_are_normalized;
    int32_t *basis_primitive_offsets;
    double *basis_exponents;
    double *basis_contraction_coefficients;
};

static char *aim_atomic_spectrum_copy_string(const char *source)
{
    size_t length;
    char *copy;
    if (source == NULL) return NULL;
    length = strlen(source);
    if (length == SIZE_MAX) return NULL;
    copy = (char *)malloc(length + 1u);
    if (copy == NULL) return NULL;
    memcpy(copy, source, length + 1u);
    return copy;
}

static int aim_atomic_spectrum_token_valid(const char *text)
{
    if (text == NULL || text[0] == '\0') return 0;
    for (const unsigned char *p = (const unsigned char *)text; *p != 0u; ++p) {
        if (*p <= 0x20u || *p == 0x7fu) return 0;
    }
    return 1;
}

static int aim_atomic_spectrum_term_equal(const aim_atomic_term *left, const aim_atomic_term *right)
{
    return left->l == right->l && left->two_s == right->two_s &&
           left->two_j == right->two_j && left->parity == right->parity;
}

static int32_t aim_atomic_spectrum_term_from_state(
    const aim_atomic_spectrum_state *state,
    aim_atomic_term *term_out,
    uint64_t *dimension_out)
{
    uint64_t dimension;
    if (state == NULL || term_out == NULL || dimension_out == NULL) return AIM_ERR_ARG;
    if (state->parity != 1 && state->parity != -1) return AIM_ERR_ARG;
    if (state->two_j == -1) {
        uint64_t orbital_dimension;
        uint64_t spin_dimension;
        if (state->l < 0 || state->two_s < 0 ||
            (uint64_t)state->l > (UINT64_MAX - 1u) / 2u) return AIM_ERR_ARG;
        orbital_dimension = 2u * (uint64_t)state->l + 1u;
        spin_dimension = (uint64_t)state->two_s + 1u;
        if (spin_dimension == 0u || orbital_dimension > UINT64_MAX / spin_dimension) return AIM_ERR_RANGE;
        dimension = orbital_dimension * spin_dimension;
        term_out->l = state->l;
        term_out->two_s = state->two_s;
        term_out->two_j = -1;
    } else {
        if (state->l != -1 || state->two_s != -1 || state->two_j < 0) return AIM_ERR_ARG;
        dimension = (uint64_t)state->two_j + 1u;
        term_out->l = -1;
        term_out->two_s = -1;
        term_out->two_j = state->two_j;
    }
    if (dimension == 0u) return AIM_ERR_RANGE;
    term_out->parity = state->parity;
    *dimension_out = dimension;
    return AIM_OK;
}

static size_t aim_atomic_spectrum_find_multiplet(
    const aim_atomic_spectrum *spectrum,
    int64_t multiplet_id)
{
    for (size_t i = 0u; i < spectrum->n_multiplets; ++i) {
        if (spectrum->multiplets[i].multiplet_id == multiplet_id) return i;
    }
    return SIZE_MAX;
}

static int32_t aim_atomic_spectrum_validate_states(
    const aim_atomic_spectrum_spec *spec,
    aim_atomic_spectrum *spectrum)
{
    size_t multiplet_count = 0u;
    if (spec->states == NULL || spec->n_states == 0u) return AIM_ERR_ARG;
    if (spec->n_states > SIZE_MAX / sizeof(*spectrum->states) ||
        spec->n_states > SIZE_MAX / sizeof(*spectrum->multiplets)) return AIM_ERR_RANGE;
    spectrum->states = (aim_atomic_spectrum_state_internal *)calloc(spec->n_states, sizeof(*spectrum->states));
    spectrum->multiplets = (aim_atomic_spectrum_multiplet_internal *)calloc(spec->n_states,
                                                                            sizeof(*spectrum->multiplets));
    if (spectrum->states == NULL || spectrum->multiplets == NULL) return AIM_ERR_NOMEM;
    spectrum->n_states = spec->n_states;

    for (size_t i = 0u; i < spec->n_states; ++i) {
        const aim_atomic_spectrum_state *state = &spec->states[i];
        aim_atomic_spectrum_state_internal *destination = &spectrum->states[i];
        size_t group_index;
        int32_t status;
        if (state->state_id < 0 || state->multiplet_id < 0 || state->member_index < 0 ||
            state->solved != 1 || state->converged != 1 || !isfinite(state->energy_hartree)) return AIM_ERR_ARG;
        for (size_t j = 0u; j < i; ++j) {
            if (spec->states[j].state_id == state->state_id) return AIM_ERR_ARG;
        }
        status = aim_atomic_spectrum_term_from_state(state, &destination->term, &destination->dimension);
        if (status != AIM_OK) return status;
        if ((uint64_t)state->member_index >= destination->dimension) return AIM_ERR_ARG;
        destination->info = *state;

        group_index = SIZE_MAX;
        for (size_t j = 0u; j < multiplet_count; ++j) {
            if (spectrum->multiplets[j].multiplet_id == state->multiplet_id) {
                group_index = j;
                break;
            }
        }
        if (group_index == SIZE_MAX) {
            aim_atomic_spectrum_multiplet_internal *group = &spectrum->multiplets[multiplet_count];
            group->multiplet_id = state->multiplet_id;
            group->term = destination->term;
            group->dimension = destination->dimension;
            group->n_members = 0u;
            group_index = multiplet_count++;
            spectrum->n_multiplets = multiplet_count;
        } else {
            const aim_atomic_spectrum_multiplet_internal *group = &spectrum->multiplets[group_index];
            double reference_energy = state->energy_hartree;
            if (!aim_atomic_spectrum_term_equal(&group->term, &destination->term) ||
                group->dimension != destination->dimension) return AIM_ERR_ARG;
            for (size_t j = 0u; j < i; ++j) {
                if (spec->states[j].multiplet_id != state->multiplet_id) continue;
                if (spec->states[j].member_index == state->member_index) return AIM_ERR_ARG;
                reference_energy = spec->states[j].energy_hartree;
                break;
            }
            if (fabs(state->energy_hartree - reference_energy) > spec->energy_tolerance_hartree *
                fmax(1.0, fmax(fabs(state->energy_hartree), fabs(reference_energy)))) return AIM_ERR_UNSUPPORTED;
        }
        spectrum->multiplets[group_index].n_members += 1u;
    }

    spectrum->n_multiplets = multiplet_count;
    for (size_t i = 0u; i < spectrum->n_multiplets; ++i) {
        const aim_atomic_spectrum_multiplet_internal *group = &spectrum->multiplets[i];
        if (group->n_members != group->dimension) return AIM_ERR_UNSUPPORTED;
        for (uint64_t member = 0u; member < group->dimension; ++member) {
            size_t count = 0u;
            for (size_t j = 0u; j < spectrum->n_states; ++j) {
                if (spectrum->states[j].info.multiplet_id == group->multiplet_id &&
                    (uint64_t)spectrum->states[j].info.member_index == member) ++count;
            }
            if (count != 1u) return AIM_ERR_UNSUPPORTED;
        }
    }
    return AIM_OK;
}

static int32_t aim_atomic_spectrum_validate_archive_states(
    const aim_atomic_spectrum_spec *spec)
{
    if (spec->rdm_archive == NULL) return AIM_OK;
    for (size_t i = 0u; i < spec->n_states; ++i) {
        aim_rdm_state archived;
        int found = 0;
        for (size_t j = 0u; j < aim_rdm_archive_state_count(spec->rdm_archive); ++j) {
            int32_t status = aim_rdm_archive_state_info(spec->rdm_archive, j, &archived);
            if (status != AIM_OK) return status;
            if (archived.state_id != spec->states[i].state_id) continue;
            if (found) return AIM_ERR_PARSE;
            found = 1;
            if (!archived.has_energy || archived.solved != 1 || archived.converged != 1 ||
                !isfinite(archived.energy) ||
                fabs(archived.energy - spec->states[i].energy_hartree) >
                    spec->energy_tolerance_hartree *
                    fmax(1.0, fmax(fabs(archived.energy), fabs(spec->states[i].energy_hartree)))) return AIM_ERR_PARSE;
            if (archived.method != NULL && spec->method_id != NULL &&
                strcmp(archived.method, spec->method_id) != 0) return AIM_ERR_PARSE;
        }
        if (!found) return AIM_ERR_UNSUPPORTED;
    }
    return AIM_OK;
}

static int aim_atomic_spectrum_initial_selected(
    const aim_atomic_spectrum *spectrum,
    int64_t multiplet_id)
{
    if (spectrum->n_initial_multiplet_filter == 0u) return 1;
    for (size_t i = 0u; i < spectrum->n_initial_multiplet_filter; ++i) {
        if (spectrum->initial_multiplet_filter[i] == multiplet_id) return 1;
    }
    return 0;
}

static int32_t aim_atomic_spectrum_validate_ensemble(
    const aim_atomic_spectrum_spec *spec)
{
    if (spec->ensemble_result == NULL) return AIM_OK;
    if (aim_gasscf_ensemble_result_state_count(spec->ensemble_result) != spec->n_states) return AIM_ERR_PARSE;
    for (size_t i = 0u; i < spec->n_states; ++i) {
        size_t matches = 0u;
        for (size_t j = 0u; j < spec->n_states; ++j) {
            aim_gasscf_ensemble_state_info info;
            int32_t status = aim_gasscf_ensemble_result_state_info(spec->ensemble_result, j, &info);
            if (status != AIM_OK) return status;
            if (info.state_id != spec->states[i].state_id) continue;
            ++matches;
            if (!info.has_physical_energy || info.solved != 1 || info.converged != 1 ||
                fabs(info.physical_energy_hartree - spec->states[i].energy_hartree) >
                    spec->energy_tolerance_hartree *
                    fmax(1.0, fmax(fabs(info.physical_energy_hartree),
                                  fabs(spec->states[i].energy_hartree)))) return AIM_ERR_PARSE;
        }
        if (matches != 1u) return AIM_ERR_PARSE;
    }
    return AIM_OK;
}

static int32_t aim_atomic_spectrum_m1_factor(
    const aim_atomic_spectrum_state_internal *initial,
    const aim_atomic_spectrum_state_internal *final,
    int32_t q,
    double *factor_out)
{
    if (initial == NULL || final == NULL || factor_out == NULL || q < -1 || q > 1)
        return AIM_ERR_ARG;
    *factor_out = 0.0;
    if (initial->term.two_j != -1 || final->term.two_j != -1) {
        return aim_atomic_tensor_factor(&initial->term, initial->info.member_index,
                                        &final->term, final->info.member_index,
                                        1, q, 1, factor_out);
    }
    if (initial->term.l != final->term.l || initial->term.two_s != final->term.two_s ||
        initial->term.parity != final->term.parity) return AIM_OK;

    const int32_t l = initial->term.l;
    const int32_t two_s = initial->term.two_s;
    const int32_t spin_dimension = two_s + 1;
    const int32_t initial_ml = initial->info.member_index / spin_dimension - l;
    const int32_t final_ml = final->info.member_index / spin_dimension - l;
    const int32_t initial_ms2 = 2 * (initial->info.member_index % spin_dimension) - two_s;
    const int32_t final_ms2 = 2 * (final->info.member_index % spin_dimension) - two_s;
    int allowed = 0;
    if (q == 0) {
        allowed = (initial_ml == final_ml && initial_ms2 == final_ms2 && (l > 0 || two_s > 0));
    } else if (q == 1) {
        allowed = (final_ml == initial_ml + 1 && final_ms2 == initial_ms2 && initial_ml < l) ||
                  (final_ml == initial_ml && final_ms2 == initial_ms2 + 2 && initial_ms2 < two_s);
    } else {
        allowed = (final_ml == initial_ml - 1 && final_ms2 == initial_ms2 && initial_ml > -l) ||
                  (final_ml == initial_ml && final_ms2 == initial_ms2 - 2 && initial_ms2 > -two_s);
    }
    *factor_out = allowed ? 1.0 : 0.0;
    return AIM_OK;
}

static size_t aim_atomic_spectrum_find_operator(
    const aim_atomic_spectrum *spectrum,
    const char *operator_id)
{
    for (size_t i = 0u; i < spectrum->n_operators; ++i) {
        if (strcmp(spectrum->operators[i].operator_id, operator_id) == 0) return i;
    }
    return SIZE_MAX;
}

static int32_t aim_atomic_spectrum_validate_operator_components(
    const aim_atomic_spectrum_spec *spec,
    aim_atomic_spectrum *spectrum)
{
    size_t max_matrix_count = 0u;
    if (spec->operator_components == NULL || spec->n_operator_components == 0u) return AIM_ERR_ARG;
    if (spec->n_operator_components > SIZE_MAX / sizeof(*spectrum->operators)) return AIM_ERR_RANGE;
    spectrum->operators = (aim_atomic_spectrum_operator_internal *)calloc(spec->n_operator_components,
                                                                          sizeof(*spectrum->operators));
    if (spectrum->operators == NULL) return AIM_ERR_NOMEM;
    for (size_t i = 0u; i < spec->n_operator_components; ++i) {
        const aim_atomic_operator_component *component = &spec->operator_components[i];
        aim_atomic_spectrum_operator_internal *family;
        size_t family_index;
        size_t n_basis;
        size_t matrix_count;
        int q_index;
        if (!aim_atomic_spectrum_token_valid(component->operator_id) ||
            !aim_atomic_spectrum_token_valid(component->units) ||
            !aim_atomic_spectrum_token_valid(component->basis_id) ||
            (component->kind != AIM_ATOMIC_OPERATOR_ELECTRIC &&
             component->kind != AIM_ATOMIC_OPERATOR_MAGNETIC) ||
            component->rank < 0 || component->rank > 2 ||
            component->q < -component->rank || component->q > component->rank ||
            (component->parity != 1 && component->parity != -1) ||
            component->n_basis == 0u ||
            component->real_matrix == NULL) return AIM_ERR_ARG;
        n_basis = (size_t)component->n_basis;
        if ((uint64_t)n_basis != component->n_basis) return AIM_ERR_RANGE;
        if (component->basis_id == NULL || strcmp(component->basis_id, spec->basis_id) != 0) return AIM_ERR_UNSUPPORTED;
        if (n_basis > SIZE_MAX / n_basis) return AIM_ERR_RANGE;
        matrix_count = n_basis * n_basis;
        if (matrix_count > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
        if (matrix_count > max_matrix_count) max_matrix_count = matrix_count;
        q_index = component->q + 2;
        family_index = aim_atomic_spectrum_find_operator(spectrum, component->operator_id);
        if (family_index == SIZE_MAX) {
            family_index = spectrum->n_operators++;
            family = &spectrum->operators[family_index];
            family->operator_id = aim_atomic_spectrum_copy_string(component->operator_id);
            family->units = aim_atomic_spectrum_copy_string(component->units);
            family->basis_id = aim_atomic_spectrum_copy_string(component->basis_id);
            family->kind = component->kind;
            family->rank = component->rank;
            family->parity = component->parity;
            family->n_basis = component->n_basis;
            if (family->operator_id == NULL || family->units == NULL || family->basis_id == NULL) return AIM_ERR_NOMEM;
        } else {
            family = &spectrum->operators[family_index];
            if (family->kind != component->kind || family->rank != component->rank ||
                family->parity != component->parity || family->n_basis != component->n_basis ||
                strcmp(family->units, component->units) != 0 ||
                strcmp(family->basis_id, component->basis_id) != 0) return AIM_ERR_ARG;
        }
        if (family->component[q_index] != NULL) return AIM_ERR_ARG;
        family->component[q_index] = component;
        for (size_t value = 0u; value < matrix_count; ++value) {
            if (!isfinite(component->real_matrix[value]) ||
                (component->imag_matrix != NULL && !isfinite(component->imag_matrix[value]))) return AIM_ERR_RANGE;
        }
    }

    for (size_t i = 0u; i < spectrum->n_operators; ++i) {
        aim_atomic_spectrum_operator_internal *family = &spectrum->operators[i];
        for (int q = -family->rank; q <= family->rank; ++q) {
            if (family->component[q + 2] == NULL) return AIM_ERR_ARG;
            const aim_atomic_operator_component *left = family->component[q + 2];
            const aim_atomic_operator_component *right = family->component[-q + 2];
            double sign = (q % 2 == 0) ? 1.0 : -1.0;
            for (size_t row = 0u; row < (size_t)family->n_basis; ++row) {
                for (size_t col = 0u; col < (size_t)family->n_basis; ++col) {
                    size_t ij = row * (size_t)family->n_basis + col;
                    size_t ji = col * (size_t)family->n_basis + row;
                    double left_re = left->real_matrix[ij];
                    double left_im = left->imag_matrix ? left->imag_matrix[ij] : 0.0;
                    double right_re = right->real_matrix[ji];
                    double right_im = right->imag_matrix ? right->imag_matrix[ji] : 0.0;
                    double defect_re = left_re - sign * right_re;
                    double defect_im = left_im + sign * right_im;
                    double scale = fmax(1.0, fmax(hypot(left_re, left_im), hypot(right_re, right_im)));
                    if (hypot(defect_re, defect_im) > spec->operator_tolerance * scale) return AIM_ERR_ARG;
                }
            }
        }
        if (family->kind == AIM_ATOMIC_OPERATOR_MAGNETIC &&
            (family->rank != 1 || family->parity != 1 ||
            strcmp(family->operator_id, "electronic_magnetic_dipole_minus_L_gS") != 0 ||
             strcmp(family->units, "mu_B") != 0)) return AIM_ERR_UNSUPPORTED;
    }
    if ((uint64_t)max_matrix_count != max_matrix_count ||
        (uint64_t)max_matrix_count > UINT64_MAX / (2u * sizeof(double))) return AIM_ERR_RANGE;
    spectrum->pair_rdm_workspace_bytes = (uint64_t)max_matrix_count * 2u * sizeof(double);
    return AIM_OK;
}

static int32_t aim_atomic_spectrum_validate_position_components(
    const aim_atomic_spectrum_spec *spec,
    const aim_atomic_operator_component **scalar_out,
    const aim_atomic_operator_component *quadrupole_out[5])
{
    *scalar_out = NULL;
    for (size_t q = 0u; q < 5u; ++q) quadrupole_out[q] = NULL;
    if (spec->n_position_moment_components == 0u) {
        return (spec->position_moment_components == NULL && spec->position_moments_exact == 0) ? AIM_OK : AIM_ERR_ARG;
    }
    if (spec->position_moment_components == NULL || spec->n_position_moment_components != 6u ||
        spec->position_moments_exact != 1) return AIM_ERR_ARG;
    for (size_t i = 0u; i < spec->n_position_moment_components; ++i) {
        const aim_atomic_operator_component *component = &spec->position_moment_components[i];
        size_t n_basis;
        size_t matrix_count;
        if (component->kind != AIM_ATOMIC_OPERATOR_POSITION || component->parity != 1 ||
            !aim_atomic_spectrum_token_valid(component->operator_id) ||
            !aim_atomic_spectrum_token_valid(component->units) || strcmp(component->units, "bohr2") != 0 ||
            !aim_atomic_spectrum_token_valid(component->basis_id) ||
            strcmp(component->basis_id, spec->basis_id) != 0 || component->n_basis == 0u ||
            component->real_matrix == NULL) return AIM_ERR_ARG;
        n_basis = (size_t)component->n_basis;
        if ((uint64_t)n_basis != component->n_basis || n_basis > SIZE_MAX / n_basis) return AIM_ERR_RANGE;
        matrix_count = n_basis * n_basis;
        if (matrix_count > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
        if (component->rank == 0 && component->q == 0 &&
            strcmp(component->operator_id, "position_r2_scalar") == 0) {
            if (*scalar_out != NULL) return AIM_ERR_ARG;
            *scalar_out = component;
        } else if (component->rank == 2 && component->q >= -2 && component->q <= 2 &&
                   strcmp(component->operator_id, "position_r2_quadrupole") == 0) {
            size_t q_index = (size_t)(component->q + 2);
            if (quadrupole_out[q_index] != NULL) return AIM_ERR_ARG;
            quadrupole_out[q_index] = component;
        } else return AIM_ERR_UNSUPPORTED;
        for (size_t value = 0u; value < matrix_count; ++value) {
            if (!isfinite(component->real_matrix[value]) ||
                (component->imag_matrix != NULL && !isfinite(component->imag_matrix[value]))) return AIM_ERR_RANGE;
        }
    }
    if (*scalar_out == NULL) return AIM_ERR_ARG;
    for (size_t q_index = 0u; q_index < 5u; ++q_index) {
        if (quadrupole_out[q_index] == NULL) return AIM_ERR_ARG;
        const int q = (int)q_index - 2;
        const aim_atomic_operator_component *left = quadrupole_out[q_index];
        const aim_atomic_operator_component *right = quadrupole_out[(size_t)(-q + 2)];
        if (left->n_basis != (*scalar_out)->n_basis || right->n_basis != (*scalar_out)->n_basis)
            return AIM_ERR_ARG;
        double sign = (q % 2 == 0) ? 1.0 : -1.0;
        for (size_t row = 0u; row < (size_t)left->n_basis; ++row) {
            for (size_t col = 0u; col < (size_t)left->n_basis; ++col) {
                size_t ij = row * (size_t)left->n_basis + col;
                size_t ji = col * (size_t)left->n_basis + row;
                double left_re = left->real_matrix[ij];
                double left_im = left->imag_matrix ? left->imag_matrix[ij] : 0.0;
                double right_re = right->real_matrix[ji];
                double right_im = right->imag_matrix ? right->imag_matrix[ji] : 0.0;
                double defect_re = left_re - sign * right_re;
                double defect_im = left_im + sign * right_im;
                double scale = fmax(1.0, fmax(hypot(left_re, left_im), hypot(right_re, right_im)));
                if (hypot(defect_re, defect_im) > spec->operator_tolerance * scale) return AIM_ERR_ARG;
            }
        }
    }
    if ((*scalar_out)->n_basis != quadrupole_out[0]->n_basis) return AIM_ERR_ARG;
    for (size_t row = 0u; row < (size_t)(*scalar_out)->n_basis; ++row) {
        for (size_t col = 0u; col < (size_t)(*scalar_out)->n_basis; ++col) {
            size_t ij = row * (size_t)(*scalar_out)->n_basis + col;
            size_t ji = col * (size_t)(*scalar_out)->n_basis + row;
            double left_re = (*scalar_out)->real_matrix[ij];
            double left_im = (*scalar_out)->imag_matrix ? (*scalar_out)->imag_matrix[ij] : 0.0;
            double right_re = (*scalar_out)->real_matrix[ji];
            double right_im = (*scalar_out)->imag_matrix ? (*scalar_out)->imag_matrix[ji] : 0.0;
            double scale = fmax(1.0, fmax(hypot(left_re, left_im), hypot(right_re, right_im)));
            if (hypot(left_re - right_re, left_im + right_im) > spec->operator_tolerance * scale)
                return AIM_ERR_ARG;
        }
    }
    return AIM_OK;
}

static int32_t aim_atomic_spectrum_get_transition_rdm(
    const aim_atomic_spectrum_spec *spec,
    const aim_atomic_spectrum_operator_internal *family,
    int64_t bra_state_id,
    int64_t ket_state_id,
    aim_atomic_spectrum *spectrum,
    aim_rdm_record *record_out)
{
    size_t matches = 0u;
    aim_rdm_record candidate;
    memset(&candidate, 0, sizeof(candidate));
    if (spec->transition_rdm_provider != NULL) {
        int32_t status = spec->transition_rdm_provider(spec->transition_rdm_user_data,
                                                       bra_state_id, ket_state_id,
                                                       spec->transition_density_kind,
                                                       family->basis_id, &candidate);
        if (status != AIM_OK) return status;
        matches = 1u;
    } else {
        for (size_t i = 0u; i < aim_rdm_archive_record_count(spec->rdm_archive); ++i) {
            aim_rdm_record record;
            int32_t status = aim_rdm_archive_record_info(spec->rdm_archive, i, &record);
            if (status != AIM_OK) return status;
            if (record.bra_state_id != bra_state_id || record.ket_state_id != ket_state_id ||
                record.rank != 1u || record.density_kind == NULL ||
                strcmp(record.density_kind, spec->transition_density_kind) != 0 ||
                record.n_axes != 2u || record.basis_by_axis == NULL ||
                record.basis_by_axis[0] == NULL || record.basis_by_axis[1] == NULL ||
                strcmp(record.basis_by_axis[0], family->basis_id) != 0 ||
                strcmp(record.basis_by_axis[1], family->basis_id) != 0) continue;
            candidate = record;
            ++matches;
        }
    }
    if (matches == 0u) return AIM_ERR_UNSUPPORTED;
    if (matches != 1u) return AIM_ERR_PARSE;
    if (candidate.bra_state_id != bra_state_id || candidate.ket_state_id != ket_state_id ||
        candidate.rank != 1u || candidate.n_axes != 2u || candidate.density_kind == NULL ||
        strcmp(candidate.density_kind, spec->transition_density_kind) != 0 ||
        candidate.basis_by_axis == NULL || candidate.basis_by_axis[0] == NULL ||
        candidate.basis_by_axis[1] == NULL ||
        strcmp(candidate.basis_by_axis[0], family->basis_id) != 0 ||
        strcmp(candidate.basis_by_axis[1], family->basis_id) != 0 ||
        candidate.species_by_axis == NULL || candidate.spin_component_by_axis == NULL || candidate.dimensions == NULL ||
        candidate.species_by_axis[0] == NULL || candidate.species_by_axis[1] == NULL ||
        candidate.real_values == NULL || candidate.value_count != (size_t)family->n_basis * (size_t)family->n_basis ||
        candidate.dimensions[0] != family->n_basis || candidate.dimensions[1] != family->n_basis ||
        strcmp(candidate.species_by_axis[0], "electron") != 0 ||
        strcmp(candidate.species_by_axis[1], "electron") != 0 ||
        candidate.normalization == NULL ||
        (strcmp(candidate.normalization, "particle_number") != 0 &&
         strcmp(candidate.normalization, "particle_counting") != 0) ||
        candidate.index_convention == NULL || strcmp(candidate.index_convention, AIM_RDM_INDEX_CANONICAL_V1) != 0 ||
        candidate.metric_convention == NULL ||
        strcmp(candidate.metric_convention, AIM_RDM_METRIC_ORTHONORMAL_DELTA) != 0 ||
        candidate.basis_scope == NULL || !aim_atomic_spectrum_token_valid(candidate.basis_scope) ||
        !aim_atomic_spectrum_token_valid(candidate.representation)) return AIM_ERR_PARSE;
    for (size_t i = 0u; i < candidate.value_count; ++i) {
        if (!isfinite(candidate.real_values[i]) ||
            (candidate.imag_values != NULL && !isfinite(candidate.imag_values[i]))) return AIM_ERR_RANGE;
    }
    if (strcmp(candidate.basis_scope, "full") != 0 &&
        strcmp(candidate.basis_scope, "active_space") != 0) return AIM_ERR_UNSUPPORTED;
    if (spectrum->rdm_basis_scope == NULL) {
        spectrum->rdm_basis_scope = aim_atomic_spectrum_copy_string(candidate.basis_scope);
        if (spectrum->rdm_basis_scope == NULL) return AIM_ERR_NOMEM;
    } else if (strcmp(spectrum->rdm_basis_scope, candidate.basis_scope) != 0) {
        return AIM_ERR_UNSUPPORTED;
    }
    *record_out = candidate;
    return AIM_OK;
}

static int32_t aim_atomic_spectrum_reserve_transition(aim_atomic_spectrum *spectrum)
{
    size_t next_capacity;
    aim_atomic_transition_info *grown;
    if (spectrum->n_transitions < spectrum->transition_capacity) return AIM_OK;
    next_capacity = spectrum->transition_capacity == 0u ? 32u : spectrum->transition_capacity * 2u;
    if (next_capacity < spectrum->transition_capacity || next_capacity > SIZE_MAX / sizeof(*grown)) return AIM_ERR_RANGE;
    if (next_capacity > (size_t)AIM_ATOMIC_SPECTRUM_MAX_TRANSITION_STORAGE_BYTES / sizeof(*grown))
        return AIM_ERR_UNSUPPORTED;
    grown = (aim_atomic_transition_info *)realloc(spectrum->transitions, next_capacity * sizeof(*grown));
    if (grown == NULL) return AIM_ERR_NOMEM;
    spectrum->transitions = grown;
    spectrum->transition_capacity = next_capacity;
    return AIM_OK;
}

static int32_t aim_atomic_spectrum_contract(
    const aim_rdm_record *rdm,
    const aim_atomic_operator_component *operator_component,
    size_t matrix_count,
    double *real_out,
    double *imag_out)
{
    double sum_re = 0.0;
    double correction_re = 0.0;
    double sum_im = 0.0;
    double correction_im = 0.0;
    for (size_t i = 0u; i < matrix_count; ++i) {
        double gamma_re = rdm->real_values[i];
        double gamma_im = rdm->imag_values ? rdm->imag_values[i] : 0.0;
        double operator_re = operator_component->real_matrix[i];
        double operator_im = operator_component->imag_matrix ? operator_component->imag_matrix[i] : 0.0;
        double product_re = gamma_re * operator_re - gamma_im * operator_im;
        double product_im = gamma_re * operator_im + gamma_im * operator_re;
        double y_re = product_re - correction_re;
        double t_re = sum_re + y_re;
        correction_re = (t_re - sum_re) - y_re;
        sum_re = t_re;
        double y_im = product_im - correction_im;
        double t_im = sum_im + y_im;
        correction_im = (t_im - sum_im) - y_im;
        sum_im = t_im;
    }
    if (!isfinite(sum_re) || !isfinite(sum_im)) return AIM_ERR_RANGE;
    *real_out = sum_re;
    *imag_out = sum_im;
    return AIM_OK;
}

static int32_t aim_atomic_spectrum_build_position_expectations(
    const aim_atomic_spectrum_spec *spec,
    aim_atomic_spectrum *spectrum,
    const aim_atomic_operator_component *scalar,
    const aim_atomic_operator_component *quadrupole[5])
{
    size_t matrix_count;
    size_t magnetic_index = aim_atomic_spectrum_find_operator(
        spectrum, "electronic_magnetic_dipole_minus_L_gS");
    if (magnetic_index == SIZE_MAX) return AIM_ERR_UNSUPPORTED;
    if (scalar == NULL || quadrupole == NULL ||
        scalar->n_basis != spectrum->operators[magnetic_index].n_basis) return AIM_ERR_ARG;
    matrix_count = (size_t)scalar->n_basis * (size_t)scalar->n_basis;
    aim_atomic_spectrum_operator_internal rdm_family = {0};
    rdm_family.basis_id = spectrum->operators[magnetic_index].basis_id;
    rdm_family.n_basis = scalar->n_basis;
    for (size_t state_index = 0u; state_index < spectrum->n_states; ++state_index) {
        aim_atomic_spectrum_state_internal *state = &spectrum->states[state_index];
        aim_rdm_record rdm;
        double value_re, value_im;
        int32_t status;
        if (!aim_atomic_spectrum_initial_selected(spectrum, state->info.multiplet_id)) continue;
        status = aim_atomic_spectrum_get_transition_rdm(spec, &rdm_family,
                                                        state->info.state_id, state->info.state_id,
                                                        spectrum, &rdm);
        if (status != AIM_OK) return status;
        status = aim_atomic_spectrum_contract(&rdm, scalar, matrix_count, &value_re, &value_im);
        if (status != AIM_OK) return status;
        if (fabs(value_im) > spec->operator_tolerance * fmax(1.0, fabs(value_re)) || value_re < 0.0)
            return AIM_ERR_PARSE;
        state->position_r2 = value_re;
        for (size_t q_index = 0u; q_index < 5u; ++q_index) {
            status = aim_atomic_spectrum_contract(&rdm, quadrupole[q_index], matrix_count,
                                                  &value_re, &value_im);
            if (status != AIM_OK) return status;
            state->position_q_real[q_index] = value_re;
            state->position_q_imag[q_index] = value_im;
        }
        state->has_position_moments = 1;
    }
    return AIM_OK;
}

static int32_t aim_atomic_spectrum_build_transitions(
    const aim_atomic_spectrum_spec *spec,
    aim_atomic_spectrum *spectrum)
{
    for (size_t op_index = 0u; op_index < spectrum->n_operators; ++op_index) {
        const aim_atomic_spectrum_operator_internal *family = &spectrum->operators[op_index];
        size_t matrix_count = (size_t)family->n_basis * (size_t)family->n_basis;
        for (size_t initial_index = 0u; initial_index < spectrum->n_states; ++initial_index) {
            const aim_atomic_spectrum_state_internal *initial = &spectrum->states[initial_index];
            if (!aim_atomic_spectrum_initial_selected(spectrum, initial->info.multiplet_id)) continue;
            for (size_t final_index = 0u; final_index < spectrum->n_states; ++final_index) {
                const aim_atomic_spectrum_state_internal *final = &spectrum->states[final_index];
                double factors[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
                int allowed = 0;
                aim_rdm_record rdm;
                aim_atomic_transition_info transition;
                for (int q = -family->rank; q <= family->rank; ++q) {
                    int32_t status;
                    if (family->kind == AIM_ATOMIC_OPERATOR_MAGNETIC) {
                        status = aim_atomic_spectrum_m1_factor(initial, final, q, &factors[q + 2]);
                    } else {
                        status = aim_atomic_tensor_factor(&initial->term,
                                                          initial->info.member_index,
                                                          &final->term,
                                                          final->info.member_index,
                                                          family->rank, q, family->parity,
                                                          &factors[q + 2]);
                    }
                    if (status != AIM_OK) return status;
                    if (factors[q + 2] != 0.0) allowed = 1;
                }
                if (!allowed) continue;
                int32_t status = aim_atomic_spectrum_get_transition_rdm(spec, family,
                                                                         final->info.state_id,
                                                                         initial->info.state_id,
                                                                         spectrum, &rdm);
                if (status != AIM_OK) return status;
                memset(&transition, 0, sizeof(transition));
                transition.initial_state_id = initial->info.state_id;
                transition.final_state_id = final->info.state_id;
                transition.initial_multiplet_id = initial->info.multiplet_id;
                transition.final_multiplet_id = final->info.multiplet_id;
                transition.operator_index = op_index;
                transition.rank = family->rank;
                transition.n_components = (size_t)(2 * family->rank + 1);
                transition.delta_energy_hartree = final->info.energy_hartree - initial->info.energy_hartree;
                for (int q = -family->rank; q <= family->rank; ++q) {
                    size_t component_index = (size_t)(q + family->rank);
                    if (factors[q + 2] == 0.0) continue;
                    status = aim_atomic_spectrum_contract(&rdm, family->component[q + 2], matrix_count,
                                                          &transition.matrix_element_real[component_index],
                                                          &transition.matrix_element_imag[component_index]);
                    if (status != AIM_OK) return status;
                    transition.line_strength +=
                        transition.matrix_element_real[component_index] * transition.matrix_element_real[component_index] +
                        transition.matrix_element_imag[component_index] * transition.matrix_element_imag[component_index];
                }
                if (!isfinite(transition.line_strength)) return AIM_ERR_RANGE;
                if (family->kind == AIM_ATOMIC_OPERATOR_ELECTRIC && family->rank == 1 && family->parity == -1 &&
                    (strcmp(family->operator_id, "electric_dipole_length") == 0 ||
                     strcmp(family->operator_id, "electronic_dipole_length_electron_nucleus_relative") == 0) &&
                    strcmp(family->units, "e_bohr") == 0) {
                    transition.has_oscillator_strength = 1;
                    transition.oscillator_strength = (2.0 / 3.0) * transition.delta_energy_hartree *
                                                    transition.line_strength;
                }
                status = aim_atomic_spectrum_reserve_transition(spectrum);
                if (status != AIM_OK) return status;
                spectrum->transitions[spectrum->n_transitions++] = transition;
            }
        }
    }
    return AIM_OK;
}

static int aim_atomic_spectrum_transition_key_compare(const void *left_pointer, const void *right_pointer)
{
    const aim_atomic_spectrum_transition_key *left =
        (const aim_atomic_spectrum_transition_key *)left_pointer;
    const aim_atomic_spectrum_transition_key *right =
        (const aim_atomic_spectrum_transition_key *)right_pointer;
    if (left->operator_index != right->operator_index)
        return left->operator_index < right->operator_index ? -1 : 1;
    if (left->initial_state_id != right->initial_state_id)
        return left->initial_state_id < right->initial_state_id ? -1 : 1;
    if (left->final_state_id != right->final_state_id)
        return left->final_state_id < right->final_state_id ? -1 : 1;
    return 0;
}

static size_t aim_atomic_spectrum_transition_key_find(
    const aim_atomic_spectrum_transition_key *keys,
    size_t n_keys,
    size_t operator_index,
    int64_t initial_state_id,
    int64_t final_state_id)
{
    size_t low = 0u;
    size_t high = n_keys;
    while (low < high) {
        size_t middle = low + (high - low) / 2u;
        const aim_atomic_spectrum_transition_key *key = &keys[middle];
        int comparison;
        if (key->operator_index != operator_index)
            comparison = key->operator_index < operator_index ? -1 : 1;
        else if (key->initial_state_id != initial_state_id)
            comparison = key->initial_state_id < initial_state_id ? -1 : 1;
        else if (key->final_state_id != final_state_id)
            comparison = key->final_state_id < final_state_id ? -1 : 1;
        else return key->transition_index;
        if (comparison < 0) low = middle + 1u;
        else high = middle;
    }
    return SIZE_MAX;
}

static int32_t aim_atomic_spectrum_validate_transition_reciprocity(
    const aim_atomic_spectrum_spec *spec,
    const aim_atomic_spectrum *spectrum)
{
    aim_atomic_spectrum_transition_key *keys = NULL;
    int32_t status = AIM_OK;
    if (spectrum->n_transitions > SIZE_MAX / sizeof(*keys)) return AIM_ERR_RANGE;
    if (spectrum->n_transitions != 0u) {
        keys = (aim_atomic_spectrum_transition_key *)malloc(spectrum->n_transitions * sizeof(*keys));
        if (keys == NULL) return AIM_ERR_NOMEM;
        for (size_t i = 0u; i < spectrum->n_transitions; ++i) {
            keys[i] = (aim_atomic_spectrum_transition_key){
                spectrum->transitions[i].operator_index,
                spectrum->transitions[i].initial_state_id,
                spectrum->transitions[i].final_state_id,
                i
            };
        }
        qsort(keys, spectrum->n_transitions, sizeof(*keys), aim_atomic_spectrum_transition_key_compare);
    }
    for (size_t i = 0u; i < spectrum->n_transitions; ++i) {
        const aim_atomic_transition_info *forward = &spectrum->transitions[i];
        size_t reverse_index = aim_atomic_spectrum_transition_key_find(
            keys, spectrum->n_transitions, forward->operator_index,
            forward->final_state_id, forward->initial_state_id);
        const aim_atomic_transition_info *reverse = reverse_index == SIZE_MAX ? NULL :
            &spectrum->transitions[reverse_index];
        const aim_atomic_spectrum_operator_internal *family = &spectrum->operators[forward->operator_index];
        if (reverse == NULL) {
            if (!aim_atomic_spectrum_initial_selected(spectrum, forward->final_multiplet_id)) continue;
            status = AIM_ERR_UNSUPPORTED;
            break;
        }
        for (int q = -family->rank; q <= family->rank; ++q) {
            size_t forward_index = (size_t)(q + family->rank);
            size_t reverse_component_index = (size_t)(-q + family->rank);
            double sign = (q % 2 == 0) ? 1.0 : -1.0;
            double a_re = forward->matrix_element_real[forward_index];
            double a_im = -forward->matrix_element_imag[forward_index];
            double b_re = sign * reverse->matrix_element_real[reverse_component_index];
            double b_im = sign * reverse->matrix_element_imag[reverse_component_index];
            double scale = fmax(1.0, fmax(hypot(a_re, a_im), hypot(b_re, b_im)));
            if (hypot(a_re - b_re, a_im - b_im) > spec->operator_tolerance * scale) {
                status = AIM_ERR_PARSE;
                break;
            }
        }
        if (status != AIM_OK) break;
    }
    free(keys);
    return status;
}

static void aim_atomic_spectrum_free_members(aim_atomic_spectrum *spectrum)
{
    if (spectrum == NULL) return;
    free(spectrum->states);
    free(spectrum->multiplets);
    for (size_t i = 0u; i < spectrum->n_operators; ++i) {
        free(spectrum->operators[i].operator_id);
        free(spectrum->operators[i].units);
        free(spectrum->operators[i].basis_id);
    }
    free(spectrum->operators);
    free(spectrum->transitions);
    free(spectrum->initial_multiplet_filter);
    free(spectrum->solver_id);
    free(spectrum->method_id);
    free(spectrum->hamiltonian_id);
    free(spectrum->basis_id);
    free(spectrum->rdm_basis_scope);
    free(spectrum->nuclear_mass_source);
    free(spectrum->gas_norb);
    free(spectrum->gas_cum_min);
    free(spectrum->gas_cum_max);
    free(spectrum->basis_center_index);
    free(spectrum->basis_angular_momentum);
    free(spectrum->basis_is_cartesian);
    free(spectrum->basis_group_index);
    free(spectrum->basis_coefficients_are_normalized);
    free(spectrum->basis_primitive_offsets);
    free(spectrum->basis_exponents);
    free(spectrum->basis_contraction_coefficients);
}

int32_t aim_atomic_spectrum_build(
    const aim_atomic_spectrum_spec *spec,
    aim_atomic_spectrum **spectrum_out)
{
    aim_atomic_spectrum *spectrum;
    const aim_atomic_operator_component *position_scalar = NULL;
    const aim_atomic_operator_component *position_quadrupole[5] = {NULL, NULL, NULL, NULL, NULL};
    int32_t status;
    if (spectrum_out == NULL) return AIM_ERR_ARG;
    *spectrum_out = NULL;
    if (spec == NULL || spec->states == NULL || spec->n_states == 0u ||
        ((spec->rdm_archive == NULL) == (spec->transition_rdm_provider == NULL)) ||
        spec->transition_density_kind == NULL || spec->operator_components == NULL ||
        spec->n_operator_components == 0u || spec->field_free != 1 ||
        spec->transition_rdms_exact != 1 || spec->operator_matrices_exact != 1 ||
        !aim_atomic_spectrum_token_valid(spec->transition_density_kind) ||
        !aim_atomic_spectrum_token_valid(spec->solver_id) ||
        !aim_atomic_spectrum_token_valid(spec->method_id) ||
        !aim_atomic_spectrum_token_valid(spec->hamiltonian_id) ||
        !aim_atomic_spectrum_token_valid(spec->basis_id) ||
        (spec->position_moments_exact != 0 && spec->position_moments_exact != 1) ||
        !isfinite(spec->energy_tolerance_hartree) || spec->energy_tolerance_hartree < 0.0 ||
        !isfinite(spec->operator_tolerance) || spec->operator_tolerance < 0.0 ||
        (spec->state_space_kind != AIM_ATOMIC_STATE_SPACE_INCOMPLETE_ROOTS &&
         spec->state_space_kind != AIM_ATOMIC_STATE_SPACE_COMPLETE_FCI &&
         spec->state_space_kind != AIM_ATOMIC_STATE_SPACE_COMPLETE_ACTIVE)) return AIM_ERR_ARG;
    if (spec->state_space_kind != AIM_ATOMIC_STATE_SPACE_INCOMPLETE_ROOTS &&
        ((uint64_t)spec->n_states != spec->solver_state_space_dimension ||
         spec->solver_state_space_dimension == 0u)) return AIM_ERR_UNSUPPORTED;
    if (spec->state_space_kind == AIM_ATOMIC_STATE_SPACE_INCOMPLETE_ROOTS &&
        spec->solver_state_space_dimension != 0u && (uint64_t)spec->n_states > spec->solver_state_space_dimension)
        return AIM_ERR_ARG;
    status = aim_atomic_spectrum_validate_archive_states(spec);
    if (status != AIM_OK) return status;
    status = aim_atomic_spectrum_validate_ensemble(spec);
    if (status != AIM_OK) return status;

    spectrum = (aim_atomic_spectrum *)calloc(1u, sizeof(*spectrum));
    if (spectrum == NULL) return AIM_ERR_NOMEM;
    spectrum->state_space_kind = spec->state_space_kind;
    spectrum->solver_state_space_dimension = spec->solver_state_space_dimension;
    spectrum->energy_tolerance_hartree = spec->energy_tolerance_hartree;
    spectrum->operator_tolerance = spec->operator_tolerance;
    spectrum->solver_id = aim_atomic_spectrum_copy_string(spec->solver_id);
    spectrum->method_id = aim_atomic_spectrum_copy_string(spec->method_id);
    spectrum->hamiltonian_id = aim_atomic_spectrum_copy_string(spec->hamiltonian_id);
    spectrum->basis_id = aim_atomic_spectrum_copy_string(spec->basis_id);
    if (spectrum->solver_id == NULL || spectrum->method_id == NULL || spectrum->hamiltonian_id == NULL ||
        spectrum->basis_id == NULL) {
        aim_atomic_spectrum_free_members(spectrum);
        free(spectrum);
        return AIM_ERR_NOMEM;
    }
    status = aim_atomic_spectrum_validate_states(spec, spectrum);
    if (status == AIM_OK) status = aim_atomic_spectrum_validate_operator_components(spec, spectrum);
    if (status == AIM_OK)
        status = aim_atomic_spectrum_validate_position_components(spec, &position_scalar, position_quadrupole);
    if (status == AIM_OK) {
        if (spec->n_initial_multiplets != 0u && spec->initial_multiplet_ids == NULL) status = AIM_ERR_ARG;
        else if (spec->n_initial_multiplets > SIZE_MAX / sizeof(*spectrum->initial_multiplet_filter)) status = AIM_ERR_RANGE;
        else if (spec->n_initial_multiplets != 0u) {
            spectrum->initial_multiplet_filter = (int64_t *)calloc(spec->n_initial_multiplets,
                                                                    sizeof(*spectrum->initial_multiplet_filter));
            if (spectrum->initial_multiplet_filter == NULL) status = AIM_ERR_NOMEM;
            else {
                spectrum->n_initial_multiplet_filter = spec->n_initial_multiplets;
                for (size_t i = 0u; i < spec->n_initial_multiplets && status == AIM_OK; ++i) {
                    if (spec->initial_multiplet_ids[i] < 0 ||
                        aim_atomic_spectrum_find_multiplet(spectrum, spec->initial_multiplet_ids[i]) == SIZE_MAX) {
                        status = AIM_ERR_ARG;
                        break;
                    }
                    for (size_t j = 0u; j < i; ++j) {
                        if (spec->initial_multiplet_ids[i] == spec->initial_multiplet_ids[j]) status = AIM_ERR_ARG;
                    }
                    spectrum->initial_multiplet_filter[i] = spec->initial_multiplet_ids[i];
                }
            }
        } else if (spec->initial_multiplet_ids != NULL) {
            status = AIM_ERR_ARG;
        }
    }
    if (status == AIM_OK && spec->n_position_moment_components != 0u)
        status = aim_atomic_spectrum_build_position_expectations(spec, spectrum,
                                                                 position_scalar, position_quadrupole);
    if (status == AIM_OK) status = aim_atomic_spectrum_build_transitions(spec, spectrum);
    if (status == AIM_OK) status = aim_atomic_spectrum_validate_transition_reciprocity(spec, spectrum);
    if (status != AIM_OK) {
        aim_atomic_spectrum_free_members(spectrum);
        free(spectrum);
        return status;
    }
    for (size_t operator_index = 0u; operator_index < spectrum->n_operators; ++operator_index)
        for (size_t q = 0u; q < 5u; ++q) spectrum->operators[operator_index].component[q] = NULL;
    *spectrum_out = spectrum;
    return AIM_OK;
}

typedef struct aim_atomic_spectrum_ci_provider_data {
    const aim_atomic_ci_result *ci_result;
    size_t value_capacity;
    double *real_values;
    double *imag_values;
} aim_atomic_spectrum_ci_provider_data;

static int32_t aim_atomic_spectrum_ci_transition_provider(
    void *user_data,
    int64_t bra_state_id,
    int64_t ket_state_id,
    const char *density_kind,
    const char *basis_id,
    aim_rdm_record *record_out)
{
    aim_atomic_spectrum_ci_provider_data *provider = (aim_atomic_spectrum_ci_provider_data *)user_data;
    if (provider == NULL || provider->ci_result == NULL || density_kind == NULL || basis_id == NULL ||
        record_out == NULL || strcmp(density_kind, "transition") != 0 ||
        strcmp(basis_id, provider->ci_result->basis_id) != 0) return AIM_ERR_UNSUPPORTED;
    return aim_atomic_ci_transition_rdm(provider->ci_result, bra_state_id, ket_state_id,
                                        provider->value_capacity, provider->real_values,
                                        provider->imag_values, record_out);
}

static int32_t aim_atomic_spectrum_copy_i32_values(const int32_t *source, size_t count, int32_t **destination)
{
    *destination = NULL;
    if (count == 0u) return AIM_OK;
    if (source == NULL) return AIM_ERR_PARSE;
    if (count > SIZE_MAX / sizeof(**destination)) return AIM_ERR_RANGE;
    *destination = (int32_t *)malloc(count * sizeof(**destination));
    if (*destination == NULL) return AIM_ERR_NOMEM;
    memcpy(*destination, source, count * sizeof(**destination));
    return AIM_OK;
}

static int32_t aim_atomic_spectrum_copy_f64_values(const double *source, size_t count, double **destination)
{
    *destination = NULL;
    if (count == 0u) return AIM_OK;
    if (source == NULL) return AIM_ERR_PARSE;
    if (count > SIZE_MAX / sizeof(**destination)) return AIM_ERR_RANGE;
    *destination = (double *)malloc(count * sizeof(**destination));
    if (*destination == NULL) return AIM_ERR_NOMEM;
    memcpy(*destination, source, count * sizeof(**destination));
    return AIM_OK;
}

static int32_t aim_atomic_spectrum_copy_ci_provenance(
    const aim_atomic_ci_result *ci_result,
    aim_atomic_spectrum *spectrum)
{
    int32_t status;
    size_t n_shells, n_primitives;
    if (ci_result == NULL || spectrum == NULL || ci_result->atomic_number <= 0 ||
        ci_result->n_electrons <= 0 || ci_result->n_spin_orbitals <= 0 || ci_result->n_det <= 0 ||
        ci_result->n_gas < 0 || ci_result->n_gas > ci_result->basis.n_shells ||
        (ci_result->gas_restricted != 0 && ci_result->gas_restricted != 1) ||
        ci_result->full_dimension < (uint64_t)ci_result->n_det ||
        !isfinite(ci_result->overlap_min_ratio) || !isfinite(ci_result->overlap_defect) ||
        !isfinite(ci_result->scalar_defect) || !isfinite(ci_result->reconstruction_defect) ||
        !isfinite(ci_result->identity_defect)) return AIM_ERR_PARSE;
    spectrum->atomic_number = ci_result->atomic_number;
    spectrum->n_electrons = ci_result->n_electrons;
    spectrum->mass_number = ci_result->mass_number;
    spectrum->nuclear_mass_me = ci_result->nuclear_mass_me;
    spectrum->nuclear_mass_uncertainty_me = ci_result->nuclear_mass_uncertainty_me;
    spectrum->nuclear_mass_systematic_rms_me = ci_result->nuclear_mass_systematic_rms_me;
    spectrum->nuclear_mass_flags = ci_result->nuclear_mass_flags;
    spectrum->nuclear_mass_source = aim_atomic_spectrum_copy_string(ci_result->nuclear_mass_source);
    if (spectrum->nuclear_mass_source == NULL) return AIM_ERR_NOMEM;
    spectrum->n_spin_orbitals = ci_result->n_spin_orbitals;
    spectrum->n_determinants = ci_result->n_det;
    spectrum->gas_restricted = ci_result->gas_restricted;
    spectrum->n_gas = ci_result->n_gas;
    spectrum->parent_fci_dimension = ci_result->full_dimension;
    spectrum->overlap_min_ratio = ci_result->overlap_min_ratio;
    spectrum->overlap_defect = ci_result->overlap_defect;
    spectrum->scalar_defect = ci_result->scalar_defect;
    spectrum->reconstruction_defect = ci_result->reconstruction_defect;
    spectrum->identity_defect = ci_result->identity_defect;
    status = aim_atomic_spectrum_copy_i32_values(ci_result->gas_norb, (size_t)ci_result->n_gas,
                                                  &spectrum->gas_norb);
    if (status == AIM_OK) status = aim_atomic_spectrum_copy_i32_values(
        ci_result->cum_min, (size_t)ci_result->n_gas, &spectrum->gas_cum_min);
    if (status == AIM_OK) status = aim_atomic_spectrum_copy_i32_values(
        ci_result->cum_max, (size_t)ci_result->n_gas, &spectrum->gas_cum_max);
    if (status != AIM_OK) return status;

    if (ci_result->basis.n_shells < 0 || ci_result->basis.n_primitives < 0) return AIM_ERR_PARSE;
    n_shells = (size_t)ci_result->basis.n_shells;
    n_primitives = (size_t)ci_result->basis.n_primitives;
    if (n_shells == SIZE_MAX) return AIM_ERR_RANGE;
    status = aim_atomic_spectrum_copy_i32_values(ci_result->basis.center_index, n_shells,
                                                  &spectrum->basis_center_index);
    if (status == AIM_OK) status = aim_atomic_spectrum_copy_i32_values(
        ci_result->basis.angular_momentum, n_shells, &spectrum->basis_angular_momentum);
    if (status == AIM_OK) status = aim_atomic_spectrum_copy_i32_values(
        ci_result->basis.is_cartesian, n_shells, &spectrum->basis_is_cartesian);
    if (status == AIM_OK) status = aim_atomic_spectrum_copy_i32_values(
        ci_result->basis.group_index, n_shells, &spectrum->basis_group_index);
    if (status == AIM_OK) status = aim_atomic_spectrum_copy_i32_values(
        ci_result->basis.coefficients_are_normalized, n_shells,
        &spectrum->basis_coefficients_are_normalized);
    if (status == AIM_OK) status = aim_atomic_spectrum_copy_i32_values(
        ci_result->basis.primitive_offsets, n_shells == 0u ? 0u : n_shells + 1u,
        &spectrum->basis_primitive_offsets);
    if (status == AIM_OK) status = aim_atomic_spectrum_copy_f64_values(
        ci_result->basis.exponents, n_primitives, &spectrum->basis_exponents);
    if (status == AIM_OK) status = aim_atomic_spectrum_copy_f64_values(
        ci_result->basis.contraction_coefficients, n_primitives,
        &spectrum->basis_contraction_coefficients);
    if (status != AIM_OK) return status;
    spectrum->basis = ci_result->basis;
    spectrum->basis.center_index = spectrum->basis_center_index;
    spectrum->basis.angular_momentum = spectrum->basis_angular_momentum;
    spectrum->basis.is_cartesian = spectrum->basis_is_cartesian;
    spectrum->basis.group_index = spectrum->basis_group_index;
    spectrum->basis.coefficients_are_normalized = spectrum->basis_coefficients_are_normalized;
    spectrum->basis.primitive_offsets = spectrum->basis_primitive_offsets;
    spectrum->basis.exponents = spectrum->basis_exponents;
    spectrum->basis.contraction_coefficients = spectrum->basis_contraction_coefficients;
    spectrum->has_basis_descriptor = n_shells != 0u && n_primitives != 0u;
    spectrum->has_native_atomic_provenance = 1;
    return AIM_OK;
}

int32_t aim_atomic_spectrum_build_ci(
    const aim_atomic_ci_result *ci_result,
    double energy_tolerance_hartree,
    double operator_tolerance,
    aim_atomic_spectrum **spectrum_out)
{
    aim_atomic_spectrum_spec spec;
    aim_atomic_spectrum_ci_provider_data provider;
    aim_atomic_operator_component operator_components[6];
    double *rdm_values = NULL;
    int32_t status;
    size_t n_spin_orbitals, matrix_values;
    if (spectrum_out == NULL) return AIM_ERR_ARG;
    *spectrum_out = NULL;
    if (ci_result == NULL || ci_result->state == NULL || ci_result->n_states <= 0 ||
        ci_result->n_det <= 0 || ci_result->n_spin_orbitals <= 0 ||
        (ci_result->gas_restricted != 0 && ci_result->gas_restricted != 1) ||
        (ci_result->complete_roots != 0 && ci_result->complete_roots != 1) ||
        ci_result->hamiltonian == NULL || ci_result->basis_id == NULL ||
        !isfinite(energy_tolerance_hartree) || energy_tolerance_hartree < 0.0 ||
        !isfinite(operator_tolerance) || operator_tolerance < 0.0) return AIM_ERR_ARG;
    n_spin_orbitals = (size_t)ci_result->n_spin_orbitals;
    if (n_spin_orbitals > SIZE_MAX / n_spin_orbitals) return AIM_ERR_RANGE;
    matrix_values = n_spin_orbitals * n_spin_orbitals;
    if (matrix_values > SIZE_MAX / (2u * sizeof(*rdm_values))) return AIM_ERR_RANGE;
    rdm_values = (double *)calloc(2u * matrix_values, sizeof(*rdm_values));
    if (rdm_values == NULL) return AIM_ERR_NOMEM;
    provider.ci_result = ci_result;
    provider.value_capacity = matrix_values;
    provider.real_values = rdm_values;
    provider.imag_values = rdm_values + matrix_values;
    memcpy(operator_components, ci_result->e1, 3u * sizeof(*operator_components));
    const int include_m1 = ci_result->nuclear_mass_me == 0.0;
    if (include_m1) memcpy(operator_components + 3u, ci_result->m1, 3u * sizeof(*operator_components));
    memset(&spec, 0, sizeof(spec));
    spec.states = ci_result->state;
    spec.n_states = (size_t)ci_result->n_states;
    spec.transition_rdm_provider = aim_atomic_spectrum_ci_transition_provider;
    spec.transition_rdm_user_data = &provider;
    spec.transition_density_kind = "transition";
    spec.operator_components = operator_components;
    spec.n_operator_components = include_m1 ? 6u : 3u;
    if (include_m1) {
        spec.position_moment_components = ci_result->r2;
        spec.n_position_moment_components = 6u;
        spec.position_moments_exact = 1;
    }
    spec.state_space_kind = ci_result->complete_roots ?
        (ci_result->gas_restricted ? AIM_ATOMIC_STATE_SPACE_COMPLETE_ACTIVE : AIM_ATOMIC_STATE_SPACE_COMPLETE_FCI) :
        AIM_ATOMIC_STATE_SPACE_INCOMPLETE_ROOTS;
    spec.solver_state_space_dimension = (uint64_t)ci_result->n_det;
    spec.field_free = 1;
    spec.transition_rdms_exact = 1;
    spec.operator_matrices_exact = 1;
    spec.energy_tolerance_hartree = energy_tolerance_hartree;
    spec.operator_tolerance = operator_tolerance;
    spec.solver_id = "aim.atomic_ci.v1";
    spec.method_id = ci_result->gas_restricted ? "atomic_LS_GAS_CI" : "atomic_LS_FCI";
    spec.hamiltonian_id = ci_result->hamiltonian;
    spec.basis_id = ci_result->basis_id;
    status = aim_atomic_spectrum_build(&spec, spectrum_out);
    if (status == AIM_OK) {
        status = aim_atomic_spectrum_copy_ci_provenance(ci_result, *spectrum_out);
        if (status != AIM_OK) {
            aim_atomic_spectrum_destroy(*spectrum_out);
            *spectrum_out = NULL;
        }
    }
    free(rdm_values);
    return status;
}

void aim_atomic_spectrum_destroy(aim_atomic_spectrum *spectrum)
{
    aim_atomic_spectrum_free_members(spectrum);
    free(spectrum);
}

int32_t aim_atomic_spectrum_get_report(
    const aim_atomic_spectrum *spectrum,
    aim_atomic_spectrum_report *report_out)
{
    if (spectrum == NULL || report_out == NULL) return AIM_ERR_ARG;
    report_out->state_space_kind = spectrum->state_space_kind;
    report_out->state_space_complete = spectrum->state_space_kind != AIM_ATOMIC_STATE_SPACE_INCOMPLETE_ROOTS;
    report_out->n_states = spectrum->n_states;
    report_out->n_multiplets = spectrum->n_multiplets;
    report_out->n_operators = spectrum->n_operators;
    report_out->n_transitions = spectrum->n_transitions;
    report_out->n_initial_multiplets = spectrum->n_initial_multiplet_filter;
    report_out->initial_multiplet_ids = spectrum->initial_multiplet_filter;
    report_out->solver_state_space_dimension = spectrum->solver_state_space_dimension;
    report_out->pair_rdm_workspace_bytes = spectrum->pair_rdm_workspace_bytes;
    report_out->transition_storage_bytes = (uint64_t)spectrum->transition_capacity *
                                           (uint64_t)sizeof(*spectrum->transitions);
    report_out->solver_id = spectrum->solver_id;
    report_out->method_id = spectrum->method_id;
    report_out->hamiltonian_id = spectrum->hamiltonian_id;
    report_out->basis_id = spectrum->basis_id;
    report_out->rdm_basis_scope = spectrum->rdm_basis_scope;
    report_out->has_native_atomic_provenance = spectrum->has_native_atomic_provenance;
    report_out->atomic_number = spectrum->atomic_number;
    report_out->n_electrons = spectrum->n_electrons;
    report_out->mass_number = spectrum->mass_number;
    report_out->nuclear_mass_me = spectrum->nuclear_mass_me;
    report_out->nuclear_mass_uncertainty_me = spectrum->nuclear_mass_uncertainty_me;
    report_out->nuclear_mass_systematic_rms_me = spectrum->nuclear_mass_systematic_rms_me;
    report_out->nuclear_mass_flags = spectrum->nuclear_mass_flags;
    report_out->nuclear_mass_source = spectrum->nuclear_mass_source;
    report_out->n_spin_orbitals = spectrum->n_spin_orbitals;
    report_out->n_determinants = spectrum->n_determinants;
    report_out->gas_restricted = spectrum->gas_restricted;
    report_out->n_gas = spectrum->n_gas;
    report_out->gas_norb = spectrum->gas_norb;
    report_out->gas_cum_min = spectrum->gas_cum_min;
    report_out->gas_cum_max = spectrum->gas_cum_max;
    report_out->parent_fci_dimension = spectrum->parent_fci_dimension;
    report_out->overlap_min_ratio = spectrum->overlap_min_ratio;
    report_out->overlap_defect = spectrum->overlap_defect;
    report_out->scalar_defect = spectrum->scalar_defect;
    report_out->reconstruction_defect = spectrum->reconstruction_defect;
    report_out->identity_defect = spectrum->identity_defect;
    report_out->has_basis_descriptor = spectrum->has_basis_descriptor;
    report_out->basis = spectrum->basis;
    return AIM_OK;
}

int32_t aim_atomic_spectrum_operator_info(
    const aim_atomic_spectrum *spectrum,
    size_t operator_index,
    aim_atomic_operator_info *info_out)
{
    const aim_atomic_spectrum_operator_internal *family;
    if (spectrum == NULL || info_out == NULL) return AIM_ERR_ARG;
    if (operator_index >= spectrum->n_operators) return AIM_ERR_RANGE;
    family = &spectrum->operators[operator_index];
    info_out->operator_id = family->operator_id;
    info_out->units = family->units;
    info_out->basis_id = family->basis_id;
    info_out->kind = family->kind;
    info_out->rank = family->rank;
    info_out->parity = family->parity;
    info_out->n_basis = family->n_basis;
    return AIM_OK;
}

int32_t aim_atomic_spectrum_state_info(
    const aim_atomic_spectrum *spectrum,
    size_t state_index,
    aim_atomic_spectrum_state *state_out)
{
    if (spectrum == NULL || state_out == NULL) return AIM_ERR_ARG;
    if (state_index >= spectrum->n_states) return AIM_ERR_RANGE;
    *state_out = spectrum->states[state_index].info;
    return AIM_OK;
}

int32_t aim_atomic_spectrum_transition_info(
    const aim_atomic_spectrum *spectrum,
    size_t transition_index,
    aim_atomic_transition_info *info_out)
{
    if (spectrum == NULL || info_out == NULL) return AIM_ERR_ARG;
    if (transition_index >= spectrum->n_transitions) return AIM_ERR_RANGE;
    *info_out = spectrum->transitions[transition_index];
    return AIM_OK;
}

int32_t aim_atomic_spectrum_multiplet_line_info(
    const aim_atomic_spectrum *spectrum,
    int64_t initial_multiplet_id,
    int64_t final_multiplet_id,
    size_t operator_index,
    aim_atomic_multiplet_line_info *info_out)
{
    size_t initial_index;
    double energy_sum = 0.0;
    double strength_sum = 0.0;
    double oscillator_sum = 0.0;
    double delta_reference = 0.0;
    size_t n_pairs = 0u;
    int has_oscillator = 0;
    if (info_out != NULL) memset(info_out, 0, sizeof(*info_out));
    if (spectrum == NULL || info_out == NULL || initial_multiplet_id < 0 || final_multiplet_id < 0)
        return AIM_ERR_ARG;
    if (operator_index >= spectrum->n_operators) return AIM_ERR_RANGE;
    initial_index = aim_atomic_spectrum_find_multiplet(spectrum, initial_multiplet_id);
    if (initial_index == SIZE_MAX || aim_atomic_spectrum_find_multiplet(spectrum, final_multiplet_id) == SIZE_MAX)
        return AIM_ERR_RANGE;
    if (!aim_atomic_spectrum_initial_selected(spectrum, initial_multiplet_id)) return AIM_ERR_UNSUPPORTED;
    for (size_t i = 0u; i < spectrum->n_transitions; ++i) {
        const aim_atomic_transition_info *transition = &spectrum->transitions[i];
        if (transition->initial_multiplet_id != initial_multiplet_id ||
            transition->final_multiplet_id != final_multiplet_id ||
            transition->operator_index != operator_index) continue;
        if (n_pairs == 0u) delta_reference = transition->delta_energy_hartree;
        else if (fabs(transition->delta_energy_hartree - delta_reference) >
                 spectrum->energy_tolerance_hartree *
                 fmax(1.0, fmax(fabs(transition->delta_energy_hartree), fabs(delta_reference))))
            return AIM_ERR_UNSUPPORTED;
        energy_sum += transition->delta_energy_hartree;
        strength_sum += transition->line_strength;
        if (transition->has_oscillator_strength) {
            oscillator_sum += transition->oscillator_strength;
            has_oscillator = 1;
        }
        ++n_pairs;
    }
    if (n_pairs == 0u) return AIM_ERR_UNSUPPORTED;
    double divisor = (double)spectrum->multiplets[initial_index].n_members;
    info_out->initial_multiplet_id = initial_multiplet_id;
    info_out->final_multiplet_id = final_multiplet_id;
    info_out->operator_index = operator_index;
    info_out->n_state_pairs = n_pairs;
    info_out->delta_energy_hartree = energy_sum / (double)n_pairs;
    info_out->line_strength = strength_sum / divisor;
    info_out->has_oscillator_strength = has_oscillator;
    info_out->oscillator_strength = has_oscillator ? oscillator_sum / divisor : 0.0;
    return AIM_OK;
}

int32_t aim_atomic_spectrum_response(
    const aim_atomic_spectrum *spectrum,
    int64_t initial_multiplet_id,
    size_t operator_index,
    double frequency_hartree,
    double resonance_tolerance,
    aim_atomic_response_report *report_out)
{
    size_t multiplet_index;
    const aim_atomic_spectrum_operator_internal *family;
    double para_re[9] = {0.0}, para_im[9] = {0.0};
    double para_re_correction[9] = {0.0}, para_im_correction[9] = {0.0};
    double dia[9] = {0.0};
    size_t n_terms = 0u;
    if (report_out != NULL) memset(report_out, 0, sizeof(*report_out));
    if (spectrum == NULL || report_out == NULL || initial_multiplet_id < 0 ||
        !isfinite(frequency_hartree) || frequency_hartree < 0.0 ||
        !isfinite(resonance_tolerance) || resonance_tolerance < 0.0) return AIM_ERR_ARG;
    if (spectrum->state_space_kind == AIM_ATOMIC_STATE_SPACE_INCOMPLETE_ROOTS ||
        (uint64_t)spectrum->n_states != spectrum->solver_state_space_dimension) return AIM_ERR_UNSUPPORTED;
    if (!aim_atomic_spectrum_initial_selected(spectrum, initial_multiplet_id)) return AIM_ERR_UNSUPPORTED;
    if (operator_index >= spectrum->n_operators) return AIM_ERR_RANGE;
    family = &spectrum->operators[operator_index];
    if (family->rank != 1) return AIM_ERR_UNSUPPORTED;
    if (family->kind == AIM_ATOMIC_OPERATOR_ELECTRIC) {
        if (family->parity != -1 || (strcmp(family->operator_id, "electric_dipole_length") != 0 &&
            strcmp(family->operator_id, "electronic_dipole_length_electron_nucleus_relative") != 0) ||
            strcmp(family->units, "e_bohr") != 0) return AIM_ERR_UNSUPPORTED;
    } else if (family->kind == AIM_ATOMIC_OPERATOR_MAGNETIC) {
        if (family->parity != 1 || strcmp(family->operator_id, "electronic_magnetic_dipole_minus_L_gS") != 0 ||
            strcmp(family->units, "mu_B") != 0) return AIM_ERR_UNSUPPORTED;
    } else return AIM_ERR_UNSUPPORTED;
    multiplet_index = aim_atomic_spectrum_find_multiplet(spectrum, initial_multiplet_id);
    if (multiplet_index == SIZE_MAX) return AIM_ERR_RANGE;
    const aim_atomic_spectrum_multiplet_internal *initial_group = &spectrum->multiplets[multiplet_index];
    if (family->kind == AIM_ATOMIC_OPERATOR_MAGNETIC) {
        for (size_t member = 0u; member < spectrum->n_states; ++member) {
            const aim_atomic_spectrum_state_internal *state = &spectrum->states[member];
            if (state->info.multiplet_id != initial_multiplet_id) continue;
            if (!state->has_position_moments) return AIM_ERR_UNSUPPORTED;
        }
    }
    for (size_t i = 0u; i < spectrum->n_transitions; ++i) {
        const aim_atomic_transition_info *transition = &spectrum->transitions[i];
        double delta;
        double denominator;
        double scale;
        double coefficient_even;
        double coefficient_odd;
        if (transition->initial_multiplet_id != initial_multiplet_id ||
            transition->operator_index != operator_index || transition->line_strength == 0.0) continue;
        delta = transition->delta_energy_hartree;
        denominator = delta * delta - frequency_hartree * frequency_hartree;
        scale = fmax(1.0, fmax(delta * delta, frequency_hartree * frequency_hartree));
        if (!isfinite(denominator) || fabs(denominator) <= resonance_tolerance * scale) return AIM_ERR_UNSUPPORTED;
        /* The e^{-i omega t} retarded pair is P_ab/(Delta-omega) +
         * P_ba/(Delta+omega). Its even/odd tensor parts use Delta/omega
         * separately; applying the even coefficient to Im(P_ab) is only
         * harmless after a full time-reversal-symmetric multiplet average. */
        coefficient_even = 2.0 * delta / denominator / (double)initial_group->n_members;
        coefficient_odd = 2.0 * frequency_hartree / denominator / (double)initial_group->n_members;
        if (!isfinite(coefficient_even) || !isfinite(coefficient_odd)) return AIM_ERR_RANGE;
        const double *sr = transition->matrix_element_real;
        const double *si = transition->matrix_element_imag;
        const double root2 = sqrt(2.0);
        const double cartesian_re[3] = {(sr[0] - sr[2]) / root2, -(si[0] + si[2]) / root2, sr[1]};
        const double cartesian_im[3] = {(si[0] - si[2]) / root2, (sr[0] + sr[2]) / root2, si[1]};
        for (size_t a = 0u; a < 3u; ++a) {
            for (size_t b = 0u; b < 3u; ++b) {
                size_t ab = 3u * a + b;
                double product_re = cartesian_re[a] * cartesian_re[b] + cartesian_im[a] * cartesian_im[b];
                double product_im = cartesian_re[a] * cartesian_im[b] - cartesian_im[a] * cartesian_re[b];
                double value_re = coefficient_even * product_re;
                double value_im = coefficient_odd * product_im;
                double y_re = value_re - para_re_correction[ab];
                double t_re = para_re[ab] + y_re;
                para_re_correction[ab] = (t_re - para_re[ab]) - y_re;
                para_re[ab] = t_re;
                double y_im = value_im - para_im_correction[ab];
                double t_im = para_im[ab] + y_im;
                para_im_correction[ab] = (t_im - para_im[ab]) - y_im;
                para_im[ab] = t_im;
            }
        }
        ++n_terms;
    }
    if (family->kind == AIM_ATOMIC_OPERATOR_MAGNETIC) {
        /* With A = B x r / 2, H^(2) = [B^2 r^2 - (B.r)^2] / 8.
         * Since mu_B * B_au = E_h / 2, the susceptibility in mu_B^2/E_h
         * is <r_a r_b> - delta_ab <r^2>. */
        double r2 = 0.0;
        double r2_correction = 0.0;
        double quadrupole_re[5] = {0.0};
        double quadrupole_im[5] = {0.0};
        for (size_t member = 0u; member < spectrum->n_states; ++member) {
            const aim_atomic_spectrum_state_internal *state = &spectrum->states[member];
            if (state->info.multiplet_id != initial_multiplet_id) continue;
            double y = state->position_r2 - r2_correction;
            double t = r2 + y;
            r2_correction = (t - r2) - y;
            r2 = t;
            for (size_t q = 0u; q < 5u; ++q) {
                quadrupole_re[q] += state->position_q_real[q];
                quadrupole_im[q] += state->position_q_imag[q];
            }
        }
        r2 /= (double)initial_group->n_members;
        for (size_t q = 0u; q < 5u; ++q) {
            quadrupole_re[q] /= (double)initial_group->n_members;
            quadrupole_im[q] /= (double)initial_group->n_members;
        }
        double root_two_thirds = sqrt(2.0 / 3.0);
        double xx = r2 / 3.0 - 0.5 * root_two_thirds * quadrupole_re[2] + quadrupole_re[4];
        double yy = r2 / 3.0 - 0.5 * root_two_thirds * quadrupole_re[2] - quadrupole_re[4];
        double zz = r2 / 3.0 + root_two_thirds * quadrupole_re[2];
        double xy = quadrupole_im[4];
        double xz = 0.5 * (quadrupole_re[1] - quadrupole_re[3]);
        double yz = -0.5 * (quadrupole_im[1] + quadrupole_im[3]);
        double tensor_scale = fmax(1.0, fabs(r2));
        const double tol = spectrum->operator_tolerance * tensor_scale;
        if (fabs(quadrupole_im[2]) > tol ||
            hypot(quadrupole_re[0] - quadrupole_re[4], quadrupole_im[0] + quadrupole_im[4]) > tol ||
            hypot(quadrupole_re[1] + quadrupole_re[3], quadrupole_im[1] - quadrupole_im[3]) > tol ||
            fabs(0.5 * (quadrupole_im[1] - quadrupole_im[3])) > tol ||
            fabs(0.5 * (quadrupole_re[1] + quadrupole_re[3])) > tol) return AIM_ERR_PARSE;
        double xx_xy_xz[9] = {
            xx - r2, xy, xz,
            xy, yy - r2, yz,
            xz, yz, zz - r2
        };
        memcpy(dia, xx_xy_xz, sizeof(dia));
    }
    for (size_t i = 0u; i < 9u; ++i)
        if (!isfinite(para_re[i]) || !isfinite(para_im[i]) || !isfinite(dia[i])) return AIM_ERR_RANGE;
    double para_trace_re = (para_re[0] + para_re[4] + para_re[8]) / 3.0;
    double para_trace_im = (para_im[0] + para_im[4] + para_im[8]) / 3.0;
    double dia_trace = (dia[0] + dia[4] + dia[8]) / 3.0;
    report_out->initial_multiplet_id = initial_multiplet_id;
    report_out->operator_index = operator_index;
    report_out->frequency_hartree = frequency_hartree;
    report_out->response = para_trace_re + dia_trace;
    report_out->paramagnetic_response = para_trace_re;
    report_out->paramagnetic_response_imag = para_trace_im;
    report_out->diamagnetic_response = dia_trace;
    report_out->response_imag = para_trace_im;
    memcpy(report_out->paramagnetic_tensor_real, para_re, sizeof(para_re));
    memcpy(report_out->paramagnetic_tensor_imag, para_im, sizeof(para_im));
    memcpy(report_out->diamagnetic_tensor, dia, sizeof(dia));
    for (size_t i = 0u; i < 9u; ++i) {
        report_out->response_tensor_real[i] = para_re[i] + dia[i];
        report_out->response_tensor_imag[i] = para_im[i];
    }
    report_out->response_units = family->kind == AIM_ATOMIC_OPERATOR_MAGNETIC ?
        "mu_B^2/E_h" : "(e_bohr)^2/E_h";
    report_out->hamiltonian_id = spectrum->hamiltonian_id;
    report_out->nuclear_mass_scope = spectrum->has_native_atomic_provenance ?
        (spectrum->nuclear_mass_me > 0.0 ? "finite_mass_com_separated_atom" : "clamped_infinite_mass_nucleus") :
        "caller_declared_hamiltonian";
    report_out->has_diamagnetic_term = family->kind == AIM_ATOMIC_OPERATOR_MAGNETIC;
    report_out->has_electron_g_factor = family->kind == AIM_ATOMIC_OPERATOR_MAGNETIC;
    report_out->electron_g_factor = family->kind == AIM_ATOMIC_OPERATOR_MAGNETIC ? AIM_G_ELECTRON : 0.0;
    report_out->finite_mass_magnetic_corrections_available = 0;
    report_out->n_terms = n_terms;
    report_out->state_space_kind = spectrum->state_space_kind;
    report_out->complete_within_declared_space = 1;
    return AIM_OK;
}
