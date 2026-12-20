/*
 * Matched helium-like FCI and nested, complete-shell atomic GAS controls.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_internal.h"
#include "aim_test_threads.h"

#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define REQUIRE(c) do { if (!(c)) { \
    fprintf(stderr, "atomic GAS ladder failed at %s:%d (%s)\n", __FILE__, __LINE__, #c); \
    return 1; \
} } while (0)

typedef struct ladder_rdm_source {
    const aim_atomic_ci_result *result;
    size_t capacity;
    double *real_values;
    double *imag_values;
} ladder_rdm_source;

static int32_t ladder_transition_rdm(void *user_data, int64_t bra_state_id,
                                     int64_t ket_state_id, const char *density_kind,
                                     const char *basis_id, aim_rdm_record *record_out)
{
    ladder_rdm_source *source = (ladder_rdm_source *)user_data;
    if (!source || !source->result || !record_out || !density_kind || !basis_id ||
        strcmp(density_kind, "transition") != 0 || strcmp(basis_id, source->result->basis_id) != 0)
        return AIM_ERR_ARG;
    return aim_atomic_ci_transition_rdm(source->result, bra_state_id, ket_state_id,
                                        source->capacity, source->real_values,
                                        source->imag_values, record_out);
}

static uint64_t choose_two(uint64_t n)
{
    return n * (n - 1u) / 2u;
}

static int same_basis(const aim_wfn_basis_shells *left, const aim_wfn_basis_shells *right)
{
    if (!left || !right || left->n_shells != right->n_shells ||
        left->n_primitives != right->n_primitives || !left->center_index || !right->center_index ||
        !left->angular_momentum || !right->angular_momentum || !left->is_cartesian ||
        !right->is_cartesian || !left->group_index || !right->group_index ||
        !left->coefficients_are_normalized || !right->coefficients_are_normalized ||
        !left->primitive_offsets || !right->primitive_offsets ||
        !left->exponents || !right->exponents || !left->contraction_coefficients ||
        !right->contraction_coefficients) return 0;
    for (int32_t i = 0; i < left->n_shells; ++i) {
        if (left->center_index[i] != right->center_index[i] ||
            left->angular_momentum[i] != right->angular_momentum[i] ||
            left->is_cartesian[i] != right->is_cartesian[i] ||
            left->group_index[i] != right->group_index[i] ||
            left->coefficients_are_normalized[i] != right->coefficients_are_normalized[i] ||
            left->primitive_offsets[i] != right->primitive_offsets[i] ||
            left->primitive_offsets[i + 1] != right->primitive_offsets[i + 1]) return 0;
    }
    for (int32_t i = 0; i < left->n_primitives; ++i)
        if (left->exponents[i] != right->exponents[i] ||
            left->contraction_coefficients[i] != right->contraction_coefficients[i]) return 0;
    return 1;
}

static int check_complete_result(const aim_atomic_ci_result *result, uint64_t parent_dimension)
{
    if (!result || result->n_det < 1 || result->n_states != result->n_det ||
        !result->complete_roots || result->full_dimension != parent_dimension ||
        result->overlap_min_ratio <= 0.0 || result->overlap_defect >= 1e-10 ||
        result->scalar_defect >= 1e-9 || result->reconstruction_defect >= 1e-9 ||
        result->identity_defect >= 1e-10 || result->basis.n_shells < 1 ||
        result->n_spin_orbitals < 2 || result->n_electrons != 2) return 0;
    int32_t spatial = 0;
    int32_t previous_l = -1;
    for (int32_t shell = 0; shell < result->basis.n_shells; ++shell) {
        const int32_t l = result->basis.angular_momentum[shell];
        if (l < 0 || l > 2 || l < previous_l) return 0;
        spatial += 2 * l + 1;
        previous_l = l;
    }
    if (result->n_spin_orbitals != 2 * spatial ||
        choose_two((uint64_t)result->n_spin_orbitals) != parent_dimension) return 0;
    int32_t multiplets = 0;
    int32_t state_index = 0;
    while (state_index < result->n_states) {
        const aim_atomic_spectrum_state *state = result->state + state_index;
        if (state->member_index != 0 || state->two_j != -1 || state->l < 0 || state->two_s < 0 ||
            (state->parity != 1 && state->parity != -1) || !state->solved || !state->converged ||
            !isfinite(state->energy_hartree)) return 0;
        const int32_t members = (2 * state->l + 1) * (state->two_s + 1);
        if (members < 1 || state_index + members > result->n_states) return 0;
        for (int32_t member = 0; member < members; ++member) {
            const aim_atomic_spectrum_state *component = result->state + state_index + member;
            if (component->member_index != member || component->multiplet_id != state->multiplet_id ||
                component->state_id != state->state_id + member || component->l != state->l ||
                component->two_s != state->two_s || component->parity != state->parity ||
                component->energy_hartree != state->energy_hartree || !component->solved ||
                !component->converged) return 0;
        }
        if (state_index && state->energy_hartree < result->state[state_index - 1].energy_hartree) return 0;
        ++multiplets;
        state_index += members;
    }
    return state_index == result->n_states && multiplets == result->n_multiplets;
}

static int compare_basis_level_order(const aim_atomic_ci_result *smaller,
                                     const aim_atomic_ci_result *larger)
{
    int32_t small_multiplet = 0;
    for (int32_t i = 0; i < smaller->n_states; ++i) {
        const aim_atomic_spectrum_state *s = smaller->state + i;
        if (s->member_index != 0) continue;
        int32_t ordinal = 0;
        for (int32_t j = 0; j < i; ++j) {
            const aim_atomic_spectrum_state *prior = smaller->state + j;
            if (prior->member_index == 0 && prior->l == s->l && prior->two_s == s->two_s &&
                prior->parity == s->parity) ++ordinal;
        }
        int32_t seen = 0;
        const aim_atomic_spectrum_state *match = NULL;
        for (int32_t j = 0; j < larger->n_states; ++j) {
            const aim_atomic_spectrum_state *candidate = larger->state + j;
            if (candidate->member_index != 0 || candidate->l != s->l ||
                candidate->two_s != s->two_s || candidate->parity != s->parity) continue;
            if (seen++ == ordinal) { match = candidate; break; }
        }
        if (!match || match->energy_hartree > s->energy_hartree + 2e-9) return 0;
        ++small_multiplet;
    }
    return small_multiplet == smaller->n_multiplets;
}

static int check_selected_rdms(const aim_atomic_ci_result *result)
{
    const size_t n = (size_t)result->n_spin_orbitals;
    if (n && n > SIZE_MAX / n) return 0;
    const size_t n2 = n * n;
    double *real_values = (double *)calloc(n2, sizeof(*real_values));
    double *imag_values = (double *)calloc(n2, sizeof(*imag_values));
    aim_rdm_archive *archive = NULL;
    int valid = 0;
    if (!real_values || !imag_values || result->n_states < 2) goto done;
    const int64_t ids[2] = {result->state[0].state_id, result->state[result->n_states - 1].state_id};
    if (aim_atomic_ci_archive(result, 2, ids, &archive) != AIM_OK ||
        aim_rdm_archive_record_count(archive) != 4u) goto done;
    const int64_t bras[2] = {ids[0], ids[0]};
    const int64_t kets[2] = {ids[0], ids[1]};
    for (size_t pair = 0u; pair < 2u; ++pair) {
        aim_rdm_record direct = {0};
        if (aim_atomic_ci_transition_rdm(result, bras[pair], kets[pair], n2,
                                         real_values, imag_values, &direct) != AIM_OK ||
            direct.rank != 1 || direct.value_count != n2 || !direct.trace_verified ||
            !direct.has_expected_trace || direct.bra_state_id != bras[pair] ||
            direct.ket_state_id != kets[pair]) goto done;
        size_t record_index = SIZE_MAX;
        for (size_t candidate = 0u; candidate < aim_rdm_archive_record_count(archive); ++candidate) {
            aim_rdm_record archived = {0};
            if (aim_rdm_archive_record_info(archive, candidate, &archived) != AIM_OK) goto done;
            if (archived.bra_state_id == bras[pair] && archived.ket_state_id == kets[pair]) {
                record_index = candidate;
                for (size_t element = 0u; element < n2; ++element)
                    if (archived.real_values[element] != real_values[element] ||
                        archived.imag_values[element] != imag_values[element]) goto done;
                if (archived.trace_real != direct.trace_real || archived.trace_imag != direct.trace_imag ||
                    archived.expected_trace_real != direct.expected_trace_real ||
                    archived.expected_trace_imag != direct.expected_trace_imag || !archived.trace_verified)
                    goto done;
                break;
            }
        }
        if (record_index == SIZE_MAX) goto done;
        if (pair == 0u && (fabs(direct.trace_real - 2.0) > 1e-12 ||
                           fabs(direct.trace_imag) > 1e-12)) goto done;
        if (pair == 1u && (fabs(direct.trace_real) > 1e-12 ||
                           fabs(direct.trace_imag) > 1e-12)) goto done;
    }
    valid = 1;
done:
    if (archive) aim_rdm_archive_destroy(archive);
    free(real_values);
    free(imag_values);
    return valid;
}

static int build_ground_response(const aim_atomic_ci_result *result,
                                 aim_atomic_response_report *response_out,
                                 size_t *transition_count_out,
                                 aim_atomic_transition_info *first_line_out)
{
    const size_t n = (size_t)result->n_spin_orbitals;
    if (!n || n > SIZE_MAX / n) return 0;
    ladder_rdm_source source = {0};
    source.result = result;
    source.capacity = n * n;
    source.real_values = (double *)calloc(source.capacity, sizeof(*source.real_values));
    source.imag_values = (double *)calloc(source.capacity, sizeof(*source.imag_values));
    aim_atomic_spectrum *spectrum = NULL;
    int valid = 0;
    if (!source.real_values || !source.imag_values) goto done;
    const int64_t initial_id = result->state[0].multiplet_id;
    const aim_atomic_spectrum_spec spec = {
        .states = result->state,
        .n_states = (size_t)result->n_states,
        .transition_rdm_provider = ladder_transition_rdm,
        .transition_rdm_user_data = &source,
        .transition_density_kind = "transition",
        .operator_components = result->e1,
        .n_operator_components = 3u,
        .initial_multiplet_ids = &initial_id,
        .n_initial_multiplets = 1u,
        .state_space_kind = result->gas_restricted ? AIM_ATOMIC_STATE_SPACE_COMPLETE_ACTIVE :
                                                     AIM_ATOMIC_STATE_SPACE_COMPLETE_FCI,
        .solver_state_space_dimension = (uint64_t)result->n_det,
        .field_free = 1,
        .transition_rdms_exact = 1,
        .operator_matrices_exact = 1,
        .energy_tolerance_hartree = 1e-10,
        .operator_tolerance = 1e-10,
        .solver_id = "aim.atomic_ci.v1",
        .method_id = result->gas_restricted ? "atomic_LS_GAS_CI" : "atomic_LS_FCI",
        .hamiltonian_id = result->hamiltonian,
        .basis_id = result->basis_id
    };
    if (aim_atomic_spectrum_build(&spec, &spectrum) != AIM_OK) goto done;
    aim_atomic_spectrum_report report = {0};
    if (aim_atomic_spectrum_get_report(spectrum, &report) != AIM_OK ||
        !report.state_space_complete || report.n_states != (size_t)result->n_states ||
        report.n_multiplets != (size_t)result->n_multiplets || report.n_operators != 1u ||
        report.n_initial_multiplets != 1u || report.initial_multiplet_ids[0] != initial_id ||
        report.solver_state_space_dimension != (uint64_t)result->n_det) goto done;
    aim_atomic_operator_info operator_info = {0};
    if (aim_atomic_spectrum_operator_info(spectrum, 0u, &operator_info) != AIM_OK ||
        operator_info.kind != AIM_ATOMIC_OPERATOR_ELECTRIC || operator_info.rank != 1 ||
        strcmp(operator_info.operator_id, result->e1[0].operator_id) != 0) goto done;
    int found_line = 0;
    aim_atomic_transition_info selected_line = {0};
    for (size_t i = 0u; i < report.n_transitions; ++i) {
        aim_atomic_transition_info transition = {0};
        if (aim_atomic_spectrum_transition_info(spectrum, i, &transition) != AIM_OK) goto done;
        if (transition.initial_multiplet_id == initial_id && transition.final_multiplet_id != initial_id &&
            transition.line_strength > 0.0 && transition.has_oscillator_strength) {
            selected_line = transition;
            found_line = 1;
            break;
        }
    }
    if (!found_line || !isfinite(selected_line.delta_energy_hartree) ||
        !isfinite(selected_line.oscillator_strength) || !(selected_line.line_strength > 0.0)) goto done;
    if (aim_atomic_spectrum_response(spectrum, initial_id, 0u, 0.0, 1e-12, response_out) != AIM_OK ||
        !isfinite(response_out->response) || !(response_out->response > 0.0) ||
        response_out->n_terms < 1u || response_out->has_diamagnetic_term) goto done;
    *transition_count_out = report.n_transitions;
    *first_line_out = selected_line;
    valid = 1;
done:
    if (spectrum) aim_atomic_spectrum_destroy(spectrum);
    free(source.imag_values);
    free(source.real_values);
    return valid;
}

static int exact_solutions_match(const aim_atomic_ci_result *left, const aim_atomic_ci_result *right)
{
    if (left->n_det != right->n_det || left->n_states != right->n_states ||
        left->n_multiplets != right->n_multiplets || left->full_dimension != right->full_dimension ||
        left->gas_restricted || right->gas_restricted || !same_basis(&left->basis, &right->basis)) return 0;
    for (int32_t i = 0; i < left->n_states; ++i) {
        const aim_atomic_spectrum_state *a = left->state + i;
        const aim_atomic_spectrum_state *b = right->state + i;
        if (a->l != b->l || a->two_s != b->two_s || a->parity != b->parity ||
            a->member_index != b->member_index || a->energy_hartree != b->energy_hartree) return 0;
        double overlap_real = 0.0, overlap_imag = 0.0;
        if (aim_atomic_ci_state_overlap_internal(left, a->state_id, right, b->state_id,
                                                 &overlap_real, &overlap_imag) != AIM_OK ||
            fabs(overlap_real * overlap_real + overlap_imag * overlap_imag - 1.0) > 2e-10) return 0;
    }
    return 1;
}

static int configure_gas(int32_t atomic_number, int rung, aim_atomic_ci_config *config,
                         int32_t *group_norb, int32_t *minimum, int32_t *maximum)
{
    if (!config || !group_norb || !minimum || !maximum || rung < 0 || rung > 2) return 0;
    config->atomic_number = atomic_number;
    config->n_electrons = 2;
    config->basis_name = "cc-pvdz";
    config->n_gas = atomic_number == 2 ? 2 : 3;
    if (atomic_number == 2) {
        group_norb[0] = 2;
        group_norb[1] = 3;
    } else {
        group_norb[0] = 3;
        group_norb[1] = 6;
        group_norb[2] = 5;
    }
    minimum[0] = rung == 0 ? 2 : (rung == 1 ? 1 : 0);
    maximum[0] = 2;
    for (int32_t group = 1; group < config->n_gas; ++group) {
        minimum[group] = 2;
        maximum[group] = 2;
    }
    /* At rung 2, all electrons can enter the first radial group. The other
     * cumulative bounds stay at two, so the final space is all s+p for Li-Ne
     * and all of the cc-pVDZ shell set for He. */
    config->gas_norb = group_norb;
    config->cum_min = minimum;
    config->cum_max = maximum;
    return 1;
}

static const char *rung_name(int rung)
{
    return rung == 0 ? "core_s" : (rung == 1 ? "s_with_single_promotion" : "complete_sp");
}

static int run_atom_ladder(aim_ctx *ctx, int32_t atomic_number, int compare_response)
{
    aim_atomic_ci_result exact = {0};
    aim_atomic_ci_result rung[3] = {{0}};
    int valid = 0;
    const uint64_t expected_dimension = atomic_number == 2 ? UINT64_C(45) : UINT64_C(378);
    const int32_t expected_spatial = atomic_number == 2 ? 5 : 14;
    aim_atomic_ci_config exact_config = {
        .atomic_number = atomic_number,
        .n_electrons = 2,
        .basis_name = "cc-pvdz"
    };
    if (aim_run_atomic_ci(ctx, &exact_config, &exact) != AIM_OK ||
        !check_complete_result(&exact, expected_dimension) ||
        exact.n_spin_orbitals != 2 * expected_spatial || exact.gas_restricted || exact.n_gas != 0 ||
        !check_selected_rdms(&exact)) goto done;
    printf("ATOMIC_GAS_CONTROL Z=%d electrons=2 basis=cc-pvdz rung=FCI parent_det=%" PRIu64
           " retained_det=%d spatial=%d multiplets=%d ground_energy_hartree=%.17g delta_FCI_hartree=%.17g\n",
           (int)atomic_number, exact.full_dimension, (int)exact.n_det, (int)expected_spatial,
           (int)exact.n_multiplets, exact.state[0].energy_hartree, 0.0);
    int32_t group_norb[AIM_ATOMIC_CI_MAX_SPATIAL] = {0};
    int32_t minimum[AIM_ATOMIC_CI_MAX_SPATIAL] = {0};
    int32_t maximum[AIM_ATOMIC_CI_MAX_SPATIAL] = {0};
    for (int current_rung = 0; current_rung < 3; ++current_rung) {
        aim_atomic_ci_config config = {0};
        const int32_t expected_retained = atomic_number == 2 ?
            (current_rung == 0 ? 6 : (current_rung == 1 ? 30 : 45)) :
            (current_rung == 0 ? 15 : (current_rung == 1 ? 87 : 153));
        if (!configure_gas(atomic_number, current_rung, &config, group_norb, minimum, maximum) ||
            aim_run_atomic_ci(ctx, &config, &rung[current_rung]) != AIM_OK ||
            !check_complete_result(&rung[current_rung], expected_dimension) ||
            rung[current_rung].n_det != expected_retained ||
            rung[current_rung].n_gas != config.n_gas ||
            rung[current_rung].gas_restricted != (rung[current_rung].n_det != (int32_t)expected_dimension) ||
            !same_basis(&exact.basis, &rung[current_rung].basis) ||
            !compare_basis_level_order(&rung[current_rung], &exact) ||
            (current_rung && !compare_basis_level_order(&rung[current_rung - 1], &rung[current_rung])) ||
            !check_selected_rdms(&rung[current_rung])) goto done;
        double overlap_real = 0.0, overlap_imag = 0.0;
        if (aim_atomic_ci_state_overlap_internal(&exact, exact.state[0].state_id,
                                                 &rung[current_rung], rung[current_rung].state[0].state_id,
                                                 &overlap_real, &overlap_imag) != AIM_OK ||
            !isfinite(overlap_real) || !isfinite(overlap_imag)) goto done;
        const double overlap_norm2 = overlap_real * overlap_real + overlap_imag * overlap_imag;
        if (overlap_norm2 > 1.0 + 2e-10) goto done;
        for (int32_t group = 0; group < config.n_gas; ++group)
            if (rung[current_rung].gas_norb[group] != group_norb[group] ||
                rung[current_rung].cum_min[group] != minimum[group] ||
                rung[current_rung].cum_max[group] != maximum[group]) goto done;
        if (rung[current_rung].state[0].energy_hartree < exact.state[0].energy_hartree - 2e-9 ||
            (current_rung && rung[current_rung].state[0].energy_hartree >
                             rung[current_rung - 1].state[0].energy_hartree + 2e-9)) goto done;
        printf("ATOMIC_GAS_CONTROL Z=%d electrons=2 basis=cc-pvdz rung=%s gas=",
               (int)atomic_number, rung_name(current_rung));
        for (int32_t group = 0; group < config.n_gas; ++group)
            printf("%s%d:%d:%d", group ? "," : "", (int)group_norb[group],
                   (int)minimum[group], (int)maximum[group]);
        printf(" parent_det=%" PRIu64 " retained_det=%d multiplets=%d ground_energy_hartree=%.17g"
               " delta_FCI_hartree=%.17g ground_overlap_real=%.17g ground_overlap_imag=%.17g"
               " ground_overlap_norm2=%.17g"
               " diagonal_trace=2 transition_trace=0 archive_match=1\n",
               rung[current_rung].full_dimension, (int)rung[current_rung].n_det,
               (int)rung[current_rung].n_multiplets, rung[current_rung].state[0].energy_hartree,
               rung[current_rung].state[0].energy_hartree - exact.state[0].energy_hartree,
               overlap_real, overlap_imag, overlap_norm2);
    }
    if (atomic_number == 2) {
        aim_atomic_response_report exact_response = {0}, gas_response = {0};
        aim_atomic_transition_info exact_line = {0}, gas_line = {0};
        size_t exact_transitions = 0u, gas_transitions = 0u;
        if (!exact_solutions_match(&exact, &rung[2]) ||
            !build_ground_response(&exact, &exact_response, &exact_transitions, &exact_line) ||
            !build_ground_response(&rung[2], &gas_response, &gas_transitions, &gas_line) ||
            exact_transitions != gas_transitions || exact_response.n_terms != gas_response.n_terms ||
            fabs(exact_response.response - gas_response.response) > 2e-12 ||
            exact_line.initial_state_id != gas_line.initial_state_id ||
            exact_line.final_state_id != gas_line.final_state_id ||
            exact_line.delta_energy_hartree != gas_line.delta_energy_hartree ||
            exact_line.line_strength != gas_line.line_strength) goto done;
        printf("ATOMIC_GAS_E1_RESPONSE Z=2 basis=cc-pvdz source=FCI initial_multiplet=%" PRId64
               " transitions=%zu first_final_state=%" PRId64 " gap_hartree=%.17g line_strength=%.17g"
               " oscillator_strength=%.17g static_response=%.17g response_units=%s response_terms=%zu\n",
               exact_line.initial_multiplet_id, exact_transitions, exact_line.final_state_id,
               exact_line.delta_energy_hartree, exact_line.line_strength,
               exact_line.oscillator_strength, exact_response.response, exact_response.response_units,
               exact_response.n_terms);
    }
    if (compare_response && atomic_number != 2) {
        aim_atomic_response_report exact_response = {0}, gas_response = {0};
        aim_atomic_transition_info exact_line = {0}, gas_line = {0};
        size_t exact_transitions = 0u, gas_transitions = 0u;
        if (!build_ground_response(&exact, &exact_response, &exact_transitions, &exact_line) ||
            !build_ground_response(&rung[2], &gas_response, &gas_transitions, &gas_line)) goto done;
        printf("ATOMIC_GAS_E1_RESPONSE Z=%d basis=cc-pvdz source=FCI initial_multiplet=%" PRId64
               " transitions=%zu gap_hartree=%.17g line_strength=%.17g static_response=%.17g"
               " response_units=%s response_terms=%zu\n",
               (int)atomic_number, exact_line.initial_multiplet_id, exact_transitions,
               exact_line.delta_energy_hartree, exact_line.line_strength, exact_response.response,
               exact_response.response_units, exact_response.n_terms);
        printf("ATOMIC_GAS_E1_RESPONSE Z=%d basis=cc-pvdz source=GAS_CI rung=%s initial_multiplet=%" PRId64
               " transitions=%zu gap_hartree=%.17g line_strength=%.17g static_response=%.17g"
               " response_units=%s response_terms=%zu\n",
               (int)atomic_number, rung_name(2), gas_line.initial_multiplet_id, gas_transitions,
               gas_line.delta_energy_hartree, gas_line.line_strength,
               gas_response.response, gas_response.response_units, gas_response.n_terms);
    }
    valid = 1;
done:
    for (int rung_index = 0; rung_index < 3; ++rung_index)
        aim_atomic_ci_result_free(&rung[rung_index]);
    aim_atomic_ci_result_free(&exact);
    return valid ? 0 : 1;
}

int main(int argc, char **argv)
{
    if (argc != 2 || (strcmp(argv[1], "quick") != 0 && strcmp(argv[1], "slow") != 0)) {
        fprintf(stderr, "usage: %s quick|slow\n", argv[0]);
        return 2;
    }
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    if (!ctx) return 1;
    int status = 0;
    if (strcmp(argv[1], "quick") == 0) status = run_atom_ladder(ctx, 2, 0);
    else {
        const int32_t atomic_numbers[3] = {3, 6, 10};
        for (size_t i = 0u; i < sizeof(atomic_numbers) / sizeof(atomic_numbers[0]) && status == 0; ++i)
            status = run_atom_ladder(ctx, atomic_numbers[i], i + 1u == sizeof(atomic_numbers) /
                                      sizeof(atomic_numbers[0]));
    }
    aim_ctx_destroy(ctx);
    if (status == 0) puts("Matched helium-like atomic FCI/GAS ladder controls passed.");
    return status;
}
