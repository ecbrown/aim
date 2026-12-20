/*
 * Native atomic state-resolved E1 spectrum and response controls.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

#define REQUIRE(condition) do { if (!(condition)) { \
    fprintf(stderr, "atomic spectrum failed at %s:%d (%s)\n", __FILE__, __LINE__, #condition); \
    return 1; \
} } while (0)

static void make_config(int atomic_number, int electrons, double exponent,
                        int32_t shell_l[2], int32_t shell_nprim[2],
                        double exponents[2], double coefficients[2],
                        aim_atomic_ci_config *config)
{
    shell_l[0] = 0;
    shell_l[1] = 1;
    shell_nprim[0] = 1;
    shell_nprim[1] = 1;
    exponents[0] = exponent;
    exponents[1] = exponent;
    coefficients[0] = 1.0;
    coefficients[1] = 1.0;
    memset(config, 0, sizeof(*config));
    config->atomic_number = atomic_number;
    config->n_electrons = electrons;
    config->n_shells = 2;
    config->n_primitives = 2;
    config->shell_l = shell_l;
    config->shell_nprim = shell_nprim;
    config->prim_exponents = exponents;
    config->prim_coeffs = coefficients;
}

static int32_t archive_transition_provider(void *user_data, int64_t bra_state_id,
                                           int64_t ket_state_id, const char *density_kind,
                                           const char *basis_id, aim_rdm_record *record_out)
{
    const aim_rdm_archive *archive = (const aim_rdm_archive *)user_data;
    if (archive == NULL || density_kind == NULL || basis_id == NULL || record_out == NULL) return AIM_ERR_ARG;
    for (size_t i = 0u; i < aim_rdm_archive_record_count(archive); ++i) {
        aim_rdm_record record;
        int32_t status = aim_rdm_archive_record_info(archive, i, &record);
        if (status != AIM_OK) return status;
        if (record.bra_state_id == bra_state_id && record.ket_state_id == ket_state_id &&
            record.density_kind != NULL && strcmp(record.density_kind, density_kind) == 0 &&
            record.n_axes == 2u && record.basis_by_axis != NULL &&
            strcmp(record.basis_by_axis[0], basis_id) == 0 &&
            strcmp(record.basis_by_axis[1], basis_id) == 0) {
            *record_out = record;
            return AIM_OK;
        }
    }
    return AIM_ERR_UNSUPPORTED;
}

static void make_m1_components(const aim_atomic_ci_result *ci,
                               int32_t n_spatial,
                               const int32_t *angular_momentum,
                               const int32_t *magnetic_number,
                               aim_atomic_operator_component components[3],
                               double real_matrices[3][64])
{
    const double inv_sqrt_two = 1.0 / sqrt(2.0);
    const size_t n_basis = (size_t)ci->n_spin_orbitals;
    for (size_t q_index = 0u; q_index < 3u; ++q_index)
        memset(real_matrices[q_index], 0, 64u * sizeof(double));
    for (int32_t spatial = 0; spatial < n_spatial; ++spatial) {
        const int32_t l = angular_momentum[spatial];
        const int32_t m = magnetic_number[spatial];
        for (int32_t spin = 0; spin < 2; ++spin) {
            const size_t row = (size_t)(2 * spatial + spin);
            const double ms = spin == 0 ? 0.5 : -0.5;
            real_matrices[1][row * n_basis + row] = -(double)m - AIM_G_ELECTRON * ms;
            if (m < l) {
                int32_t raised_spatial = -1;
                for (int32_t candidate = 0; candidate < n_spatial; ++candidate)
                    if (angular_momentum[candidate] == l && magnetic_number[candidate] == m + 1)
                        raised_spatial = candidate;
                if (raised_spatial >= 0) {
                    const size_t raised_row = (size_t)(2 * raised_spatial + spin);
                    const double ladder = sqrt((double)(l * (l + 1) - m * (m + 1)));
                    real_matrices[2][raised_row * n_basis + row] += inv_sqrt_two * ladder;
                }
            }
            if (m > -l) {
                int32_t lowered_spatial = -1;
                for (int32_t candidate = 0; candidate < n_spatial; ++candidate)
                    if (angular_momentum[candidate] == l && magnetic_number[candidate] == m - 1)
                        lowered_spatial = candidate;
                if (lowered_spatial >= 0) {
                    const size_t lowered_row = (size_t)(2 * lowered_spatial + spin);
                    const double ladder = sqrt((double)(l * (l + 1) - m * (m - 1)));
                    real_matrices[0][lowered_row * n_basis + row] -= inv_sqrt_two * ladder;
                }
            }
            if (spin == 1)
                real_matrices[2][(size_t)(2 * spatial) * n_basis + row] += AIM_G_ELECTRON * inv_sqrt_two;
            if (spin == 0)
                real_matrices[0][(size_t)(2 * spatial + 1) * n_basis + row] -= AIM_G_ELECTRON * inv_sqrt_two;
        }
    }
    for (size_t q_index = 0u; q_index < 3u; ++q_index) {
        components[q_index] = (aim_atomic_operator_component){
            .operator_id = "electronic_magnetic_dipole_minus_L_gS",
            .kind = AIM_ATOMIC_OPERATOR_MAGNETIC,
            .rank = 1,
            .q = (int32_t)q_index - 1,
            .parity = 1,
            .units = "mu_B",
            .basis_id = ci->basis_id,
            .n_basis = (uint64_t)n_basis,
            .real_matrix = real_matrices[q_index],
            .imag_matrix = NULL
        };
    }
}

static int hydrogen_e1(aim_ctx *ctx)
{
    const double exponent = 0.63;
    const double pi = acos(-1.0);
    aim_atomic_ci_config config;
    int32_t shell_l[2], shell_nprim[2];
    double exponents[2], coefficients[2];
    aim_atomic_ci_result ci = {0};
    aim_rdm_archive *archive = NULL;
    aim_atomic_spectrum *spectrum = NULL;
    aim_atomic_spectrum_spec spec;
    aim_atomic_spectrum_report report;
    aim_atomic_response_report response;
    int result = 1;
    make_config(1, 1, exponent, shell_l, shell_nprim, exponents, coefficients, &config);
    REQUIRE(aim_run_atomic_ci(ctx, &config, &ci) == AIM_OK);
    REQUIRE(ci.complete_roots && ci.n_det == 8 && ci.n_states == 8 && ci.n_multiplets == 2);
    REQUIRE(ci.state[0].l == 0 && ci.state[0].two_s == 1 && ci.state[0].parity == 1);
    REQUIRE(ci.state[2].l == 1 && ci.state[2].two_s == 1 && ci.state[2].parity == -1);
    REQUIRE(aim_atomic_ci_archive(&ci, 0, NULL, &archive) == AIM_OK);
    memset(&spec, 0, sizeof(spec));
    const int64_t initial_filter[1] = {ci.state[0].multiplet_id};
    spec.states = ci.state;
    spec.n_states = (size_t)ci.n_states;
    spec.transition_rdm_provider = archive_transition_provider;
    spec.transition_rdm_user_data = archive;
    spec.transition_density_kind = "transition";
    spec.operator_components = ci.e1;
    spec.n_operator_components = 3u;
    spec.initial_multiplet_ids = initial_filter;
    spec.n_initial_multiplets = 1u;
    spec.state_space_kind = AIM_ATOMIC_STATE_SPACE_COMPLETE_FCI;
    spec.solver_state_space_dimension = (uint64_t)ci.n_det;
    spec.field_free = 1;
    spec.transition_rdms_exact = 1;
    spec.operator_matrices_exact = 1;
    spec.energy_tolerance_hartree = 1e-10;
    spec.operator_tolerance = 1e-10;
    spec.solver_id = "aim.atomic_ci.v1";
    spec.method_id = "atomic_LS_FCI";
    spec.hamiltonian_id = ci.hamiltonian;
    spec.basis_id = ci.basis_id;
    REQUIRE(aim_atomic_spectrum_build(&spec, &spectrum) == AIM_OK);
    REQUIRE(aim_atomic_spectrum_get_report(spectrum, &report) == AIM_OK);
    REQUIRE(report.state_space_kind == AIM_ATOMIC_STATE_SPACE_COMPLETE_FCI &&
            report.state_space_complete && report.n_states == 8 && report.n_multiplets == 2 &&
            report.n_operators == 1 && report.n_transitions == 6 && report.n_initial_multiplets == 1u &&
            report.pair_rdm_workspace_bytes == 2u * 8u * 8u * sizeof(double) &&
            report.transition_storage_bytes >= report.n_transitions * sizeof(aim_atomic_transition_info) &&
            report.initial_multiplet_ids[0] == ci.state[0].multiplet_id &&
            strcmp(report.rdm_basis_scope, "full") == 0);
    REQUIRE(strcmp(report.solver_id, "aim.atomic_ci.v1") == 0 &&
            strcmp(report.hamiltonian_id, "nonrelativistic_coulomb_point_clamped") == 0);
    aim_atomic_spectrum_state state_info;
    REQUIRE(aim_atomic_spectrum_state_info(spectrum, 0u, &state_info) == AIM_OK &&
            state_info.state_id == ci.state[0].state_id && state_info.multiplet_id == ci.state[0].multiplet_id &&
            state_info.energy_hartree == ci.state[0].energy_hartree);

    const int64_t ground = ci.state[0].multiplet_id;
    const int64_t excited = ci.state[2].multiplet_id;
    const double gap = ci.state[2].energy_hartree - ci.state[0].energy_hartree;
    const double analytic_gap = exponent + (2.0 / 3.0) * sqrt(2.0 * exponent / pi);
    const double dipole = 0.5 / sqrt(exponent);
    REQUIRE(fabs(gap - analytic_gap) < 2e-12);
    double multiplet_oscillator_strength = 0.0;
    size_t transition_count = 0u;
    for (size_t i = 0u; i < report.n_transitions; ++i) {
        aim_atomic_transition_info transition;
        REQUIRE(aim_atomic_spectrum_transition_info(spectrum, i, &transition) == AIM_OK);
        if (transition.initial_multiplet_id != ground || transition.final_multiplet_id != excited) continue;
        REQUIRE(transition.has_oscillator_strength && fabs(transition.delta_energy_hartree - gap) < 1e-12);
        REQUIRE(fabs(transition.line_strength - dipole * dipole) < 2e-11);
        multiplet_oscillator_strength += transition.oscillator_strength;
        ++transition_count;
    }
    REQUIRE(transition_count == 6u);
    multiplet_oscillator_strength /= 2.0; /* average over the two initial spin members */
    REQUIRE(fabs(multiplet_oscillator_strength - gap / (2.0 * exponent)) < 2e-11);
    aim_atomic_multiplet_line_info line;
    REQUIRE(aim_atomic_spectrum_multiplet_line_info(spectrum, ground, excited, 0u, &line) == AIM_OK);
    REQUIRE(line.n_state_pairs == 6u && line.has_oscillator_strength &&
            fabs(line.delta_energy_hartree - gap) < 1e-12 &&
            fabs(line.line_strength - 3.0 * dipole * dipole) < 2e-11 &&
            fabs(line.oscillator_strength - gap / (2.0 * exponent)) < 2e-11);
    REQUIRE(aim_atomic_spectrum_response(spectrum, ground, 0u, 0.0, 1e-12, &response) == AIM_OK);
    REQUIRE(response.complete_within_declared_space && response.n_terms == 6u && response.response > 0.0);
    REQUIRE(fabs(response.response - 1.0 / (2.0 * exponent * gap)) < 2e-10);
    const double probe_frequency = 0.2;
    const double dynamic_factor = gap * gap / (gap * gap - probe_frequency * probe_frequency);
    REQUIRE(aim_atomic_spectrum_response(spectrum, ground, 0u, probe_frequency, 1e-12, &response) == AIM_OK);
    REQUIRE(fabs(response.response - dynamic_factor / (2.0 * exponent * gap)) < 2e-10 &&
            fabs(response.response_tensor_real[0] - dynamic_factor / (2.0 * exponent * gap)) < 2e-10 &&
            fabs(response.response_tensor_real[4] - dynamic_factor / (2.0 * exponent * gap)) < 2e-10 &&
            fabs(response.response_tensor_real[8] - dynamic_factor / (2.0 * exponent * gap)) < 2e-10 &&
            fabs(response.response_imag) < 2e-12 &&
            fabs(response.response_tensor_imag[1]) < 2e-12 &&
            fabs(response.response_tensor_imag[3]) < 2e-12);
    REQUIRE(aim_atomic_spectrum_response(spectrum, ground, 0u, gap, 1e-10, &response) == AIM_ERR_UNSUPPORTED);
    aim_atomic_spectrum_destroy(spectrum);
    spectrum = NULL;

    aim_atomic_operator_component magnetic[3];
    double magnetic_matrix[3][64];
    aim_rdm_archive *magnetic_archive = NULL;
    const int32_t spatial_l[4] = {0, 1, 1, 1};
    const int32_t spatial_m[4] = {0, -1, 0, 1};
    make_m1_components(&ci, 4, spatial_l, spatial_m, magnetic, magnetic_matrix);
    REQUIRE(aim_atomic_ci_archive(&ci, 0, NULL, &magnetic_archive) == AIM_OK);
    for (size_t i = 0u; i < 3u; ++i) {
        REQUIRE(magnetic[i].n_basis == 8u);
    }
    spec.operator_components = magnetic;
    spec.transition_rdm_user_data = magnetic_archive;
    spec.state_space_kind = AIM_ATOMIC_STATE_SPACE_COMPLETE_FCI;
    spec.solver_state_space_dimension = (uint64_t)ci.n_det;
    REQUIRE(aim_atomic_spectrum_build(&spec, &spectrum) == AIM_OK);
    REQUIRE(aim_atomic_spectrum_get_report(spectrum, &report) == AIM_OK && report.n_transitions == 4u);
    int saw_spin_flip = 0;
    for (size_t i = 0u; i < report.n_transitions; ++i) {
        aim_atomic_transition_info transition;
        if (aim_atomic_spectrum_transition_info(spectrum, i, &transition) != AIM_OK) continue;
        if (transition.initial_state_id == ci.state[0].state_id &&
            transition.final_state_id == ci.state[1].state_id &&
            fabs(transition.line_strength - AIM_G_ELECTRON * AIM_G_ELECTRON / 2.0) < 2e-12)
            saw_spin_flip = 1;
    }
    REQUIRE(saw_spin_flip);
    aim_atomic_spectrum_destroy(spectrum);
    spectrum = NULL;

    const int64_t p_filter[1] = {excited};
    spec.initial_multiplet_ids = p_filter;
    REQUIRE(aim_atomic_spectrum_build(&spec, &spectrum) == AIM_OK);
    REQUIRE(aim_atomic_spectrum_get_report(spectrum, &report) == AIM_OK);
    int saw_orbital_raise = 0;
    for (size_t i = 0u; i < report.n_transitions; ++i) {
        aim_atomic_transition_info transition;
        REQUIRE(aim_atomic_spectrum_transition_info(spectrum, i, &transition) == AIM_OK);
        if (transition.initial_state_id == ci.state[2].state_id &&
            transition.final_state_id == ci.state[4].state_id &&
            fabs(transition.line_strength - 1.0) < 2e-12 &&
            fabs(transition.matrix_element_real[2] - 1.0) < 2e-12)
            saw_orbital_raise = 1;
    }
    REQUIRE(saw_orbital_raise);
    aim_atomic_spectrum_destroy(spectrum);
    spectrum = NULL;

    spec.operator_components = ci.e1;
    spec.transition_rdm_user_data = archive;
    spec.initial_multiplet_ids = initial_filter;

    spec.state_space_kind = AIM_ATOMIC_STATE_SPACE_INCOMPLETE_ROOTS;
    REQUIRE(aim_atomic_spectrum_build(&spec, &spectrum) == AIM_OK);
    REQUIRE(aim_atomic_spectrum_response(spectrum, ground, 0u, 0.0, 1e-12, &response) == AIM_ERR_UNSUPPORTED);
    result = 0;
    aim_atomic_spectrum_destroy(spectrum);
    aim_rdm_archive_destroy(magnetic_archive);
    aim_rdm_archive_destroy(archive);
    aim_atomic_ci_result_free(&ci);
    return result;
}

static int hydrogen_m1_diamagnetic(aim_ctx *ctx)
{
    const double exponent = 0.63;
    /* The squared normalized Gaussian has exponent 2a. Its scalar moment
     * is 3/(4a), and the isotropic diamagnetic response is -2<r^2>/3. */
    const double r2 = 3.0 / (4.0 * exponent);
    int32_t shell_l[1] = {0};
    int32_t shell_nprim[1] = {1};
    double exponents[1] = {exponent};
    double coefficients[1] = {1.0};
    aim_atomic_ci_config config = {0};
    aim_atomic_ci_result ci = {0};
    aim_rdm_archive *archive = NULL;
    aim_atomic_spectrum *spectrum = NULL;
    aim_atomic_spectrum_spec spec = {0};
    aim_atomic_spectrum_report spectrum_report;
    aim_atomic_response_report response;
    aim_atomic_operator_component m1[3];
    aim_atomic_operator_component r2_components[6];
    double m1_matrix[3][64];
    double r2_matrix[6][64] = {{0.0}};
    int result = 1;

    config.atomic_number = 1;
    config.n_electrons = 1;
    config.n_shells = 1;
    config.n_primitives = 1;
    config.shell_l = shell_l;
    config.shell_nprim = shell_nprim;
    config.prim_exponents = exponents;
    config.prim_coeffs = coefficients;
    REQUIRE(aim_run_atomic_ci(ctx, &config, &ci) == AIM_OK);
    REQUIRE(ci.n_spin_orbitals == 2 && ci.n_states == 2 && ci.complete_roots);
    const int32_t spatial_l[1] = {0};
    const int32_t spatial_m[1] = {0};
    make_m1_components(&ci, 1, spatial_l, spatial_m, m1, m1_matrix);
    r2_matrix[0][0] = r2;
    r2_matrix[0][3] = r2;
    r2_components[0] = (aim_atomic_operator_component){
        .operator_id = "position_r2_scalar", .kind = AIM_ATOMIC_OPERATOR_POSITION,
        .rank = 0, .q = 0, .parity = 1, .units = "bohr2", .basis_id = ci.basis_id,
        .n_basis = 2u, .real_matrix = r2_matrix[0], .imag_matrix = NULL
    };
    for (size_t q_index = 0u; q_index < 5u; ++q_index) {
        r2_components[q_index + 1u] = (aim_atomic_operator_component){
            .operator_id = "position_r2_quadrupole", .kind = AIM_ATOMIC_OPERATOR_POSITION,
            .rank = 2, .q = (int32_t)q_index - 2, .parity = 1,
            .units = "bohr2", .basis_id = ci.basis_id, .n_basis = 2u,
            .real_matrix = r2_matrix[q_index + 1u], .imag_matrix = NULL
        };
    }
    REQUIRE(aim_atomic_ci_archive(&ci, 0, NULL, &archive) == AIM_OK);
    spec.states = ci.state;
    spec.n_states = (size_t)ci.n_states;
    spec.transition_rdm_provider = archive_transition_provider;
    spec.transition_rdm_user_data = archive;
    spec.transition_density_kind = "transition";
    spec.operator_components = m1;
    spec.n_operator_components = 3u;
    spec.position_moment_components = r2_components;
    spec.n_position_moment_components = 6u;
    spec.position_moments_exact = 1;
    spec.initial_multiplet_ids = &ci.state[0].multiplet_id;
    spec.n_initial_multiplets = 1u;
    spec.state_space_kind = AIM_ATOMIC_STATE_SPACE_COMPLETE_FCI;
    spec.solver_state_space_dimension = (uint64_t)ci.n_det;
    spec.field_free = 1;
    spec.transition_rdms_exact = 1;
    spec.operator_matrices_exact = 1;
    spec.energy_tolerance_hartree = 1e-10;
    spec.operator_tolerance = 1e-10;
    spec.solver_id = "aim.atomic_ci.v1";
    spec.method_id = "atomic_LS_FCI";
    spec.hamiltonian_id = ci.hamiltonian;
    spec.basis_id = ci.basis_id;
    REQUIRE(aim_atomic_spectrum_build(&spec, &spectrum) == AIM_OK);
    REQUIRE(aim_atomic_spectrum_get_report(spectrum, &spectrum_report) == AIM_OK &&
            spectrum_report.n_transitions == 4u);
    REQUIRE(aim_atomic_spectrum_response(spectrum, ci.state[0].multiplet_id,
                                         0u, 0.0, 1e-12, &response) == AIM_ERR_UNSUPPORTED);
    REQUIRE(aim_atomic_spectrum_response(spectrum, ci.state[0].multiplet_id,
                                         0u, 0.2, 1e-12, &response) == AIM_OK);
    REQUIRE(response.has_diamagnetic_term && response.has_electron_g_factor &&
            fabs(response.electron_g_factor - AIM_G_ELECTRON) < 1e-15 &&
            strcmp(response.response_units, "mu_B^2/E_h") == 0 &&
            fabs(response.paramagnetic_response) < 1e-14 &&
            fabs(response.diamagnetic_response + 1.0 / (2.0 * exponent)) < 2e-12 &&
            fabs(response.response + 1.0 / (2.0 * exponent)) < 2e-12);
    REQUIRE(fabs(response.response_tensor_real[0] + 1.0 / (2.0 * exponent)) < 2e-12 &&
            fabs(response.response_tensor_real[4] + 1.0 / (2.0 * exponent)) < 2e-12 &&
            fabs(response.response_tensor_real[8] + 1.0 / (2.0 * exponent)) < 2e-12 &&
            fabs(response.response_tensor_real[1]) < 2e-12);
    result = 0;
    aim_atomic_spectrum_destroy(spectrum);
    aim_rdm_archive_destroy(archive);
    aim_atomic_ci_result_free(&ci);
    return result;
}

static int hydrogen_p_magnetic_tensor(aim_ctx *ctx)
{
    const double exponent = 0.71;
    const double isotropic_diamagnetic = -5.0 / (6.0 * exponent);
    const int32_t shell_l[1] = {1};
    const int32_t shell_nprim[1] = {1};
    const double exponents[1] = {exponent};
    const double coefficients[1] = {1.0};
    aim_atomic_ci_config config = {0};
    aim_atomic_ci_result ci = {0};
    aim_atomic_spectrum *spectrum = NULL;
    aim_atomic_spectrum_report spectrum_report;
    aim_atomic_operator_info operator_info;
    aim_atomic_response_report response;
    int result = 1;

    config.atomic_number = 1;
    config.n_electrons = 1;
    config.n_shells = 1;
    config.n_primitives = 1;
    config.shell_l = shell_l;
    config.shell_nprim = shell_nprim;
    config.prim_exponents = exponents;
    config.prim_coeffs = coefficients;
    REQUIRE(aim_run_atomic_ci(ctx, &config, &ci) == AIM_OK);
    REQUIRE(ci.n_spin_orbitals == 6 && ci.n_states == 6 && ci.n_multiplets == 1 &&
            ci.state[0].l == 1 && ci.complete_roots);
    REQUIRE(aim_atomic_spectrum_build_ci(&ci, 1e-10, 1e-10, &spectrum) == AIM_OK);
    REQUIRE(aim_atomic_spectrum_get_report(spectrum, &spectrum_report) == AIM_OK &&
            spectrum_report.n_operators == 2u && spectrum_report.n_transitions > 0u &&
            spectrum_report.has_native_atomic_provenance && spectrum_report.atomic_number == 1);
    REQUIRE(aim_atomic_spectrum_operator_info(spectrum, 1u, &operator_info) == AIM_OK &&
            strcmp(operator_info.operator_id, "electronic_magnetic_dipole_minus_L_gS") == 0 &&
            strcmp(operator_info.units, "mu_B") == 0);
    REQUIRE(aim_atomic_spectrum_response(spectrum, ci.state[0].multiplet_id,
                                         1u, 0.0, 1e-12, &response) == AIM_ERR_UNSUPPORTED);
    REQUIRE(aim_atomic_spectrum_response(spectrum, ci.state[0].multiplet_id,
                                         1u, 0.2, 1e-12, &response) == AIM_OK);
    REQUIRE(response.has_diamagnetic_term && response.has_electron_g_factor &&
            response.n_terms > 0u && fabs(response.paramagnetic_response) < 1e-12 &&
            fabs(response.diamagnetic_response - isotropic_diamagnetic) < 2e-11 &&
            fabs(response.response - isotropic_diamagnetic) < 2e-11);
    REQUIRE(fabs(response.response_tensor_real[0] - isotropic_diamagnetic) < 2e-11 &&
            fabs(response.response_tensor_real[4] - isotropic_diamagnetic) < 2e-11 &&
            fabs(response.response_tensor_real[8] - isotropic_diamagnetic) < 2e-11 &&
            fabs(response.response_tensor_real[1]) < 2e-11 &&
            fabs(response.response_tensor_real[2]) < 2e-11 &&
            fabs(response.response_tensor_real[5]) < 2e-11);
    result = 0;
    aim_atomic_spectrum_destroy(spectrum);
    aim_atomic_ci_result_free(&ci);
    return result;
}

static int helium_spin_selection(aim_ctx *ctx)
{
    aim_atomic_ci_config config;
    int32_t shell_l[2], shell_nprim[2];
    double exponents[2], coefficients[2];
    aim_atomic_ci_result ci = {0};
    aim_atomic_spectrum *spectrum = NULL;
    aim_atomic_spectrum_report report;
    aim_atomic_response_report response;
    int64_t ground = -1, singlet_p = -1, triplet_p = -1;
    int result = 1;
    make_config(2, 2, 0.8, shell_l, shell_nprim, exponents, coefficients, &config);
    REQUIRE(aim_run_atomic_ci(ctx, &config, &ci) == AIM_OK);
    REQUIRE(ci.complete_roots && ci.n_det == 28 && ci.n_states == 28);
    REQUIRE(ci.state[0].l == 0 && ci.state[0].two_s == 0 && ci.state[0].parity == 1);
    ground = ci.state[0].multiplet_id;
    for (int32_t i = 0; i < ci.n_states; ++i) {
        const aim_atomic_spectrum_state *state = ci.state + i;
        if (state->l != 1 || state->parity != -1) continue;
        if (state->two_s == 0) singlet_p = state->multiplet_id;
        if (state->two_s == 2) triplet_p = state->multiplet_id;
    }
    REQUIRE(singlet_p >= 0 && triplet_p >= 0);
    REQUIRE(aim_atomic_spectrum_build_ci(&ci, 1e-10, 1e-10, &spectrum) == AIM_OK);
    REQUIRE(aim_atomic_spectrum_get_report(spectrum, &report) == AIM_OK && report.state_space_complete &&
            strcmp(report.rdm_basis_scope, "full") == 0 && report.has_native_atomic_provenance &&
            report.atomic_number == 2 && report.n_electrons == 2 && !report.gas_restricted &&
            report.n_gas == 0 && report.parent_fci_dimension == (uint64_t)ci.n_det &&
            report.has_basis_descriptor && report.basis.n_shells == 2 && report.basis.n_primitives == 2);
    size_t allowed_singlet = 0u;
    size_t forbidden_triplet = 0u;
    for (size_t i = 0u; i < report.n_transitions; ++i) {
        aim_atomic_transition_info transition;
        REQUIRE(aim_atomic_spectrum_transition_info(spectrum, i, &transition) == AIM_OK);
        if (transition.initial_multiplet_id != ground) continue;
        if (transition.final_multiplet_id == singlet_p) ++allowed_singlet;
        if (transition.final_multiplet_id == triplet_p) ++forbidden_triplet;
    }
    REQUIRE(allowed_singlet == 3u && forbidden_triplet == 0u);
    aim_atomic_multiplet_line_info line;
    REQUIRE(aim_atomic_spectrum_multiplet_line_info(spectrum, ground, singlet_p, 0u, &line) == AIM_OK);
    REQUIRE(line.n_state_pairs == 3u && line.has_oscillator_strength && line.line_strength > 0.0);
    REQUIRE(aim_atomic_spectrum_multiplet_line_info(spectrum, ground, triplet_p, 0u, &line) == AIM_ERR_UNSUPPORTED);
    REQUIRE(aim_atomic_spectrum_response(spectrum, ground, 0u, 0.0, 1e-12, &response) == AIM_OK);
    REQUIRE(response.response > 0.0 && response.n_terms > 0u);
    REQUIRE(aim_atomic_spectrum_response(spectrum, ground, 1u, 0.0, 1e-12, &response) == AIM_OK &&
            response.has_diamagnetic_term && response.has_electron_g_factor &&
            response.n_terms == 0u && response.paramagnetic_response == 0.0 &&
            response.diamagnetic_response < 0.0 && response.response < 0.0);
    result = 0;
    aim_atomic_spectrum_destroy(spectrum);
    aim_atomic_ci_result_free(&ci);
    return result;
}

static int deuterium_e1(aim_ctx *ctx)
{
    const double exponent = 0.63;
    int32_t shell_l[2], shell_nprim[2];
    double exponents[2], coefficients[2];
    aim_atomic_ci_config config;
    make_config(1, 1, exponent, shell_l, shell_nprim, exponents, coefficients, &config);
    config.mass_number = 2;
    aim_atomic_ci_result ci = {0};
    aim_atomic_spectrum *spectrum = NULL;
    aim_atomic_spectrum_report report;
    aim_atomic_response_report response;
    REQUIRE(aim_run_atomic_ci(ctx, &config, &ci) == AIM_OK);
    REQUIRE(aim_atomic_spectrum_build_ci(&ci, 1e-10, 1e-10, &spectrum) == AIM_OK);
    REQUIRE(aim_atomic_spectrum_get_report(spectrum, &report) == AIM_OK &&
            report.n_operators == 1u && report.mass_number == 2 &&
            report.nuclear_mass_me == ci.nuclear_mass_me &&
            !strcmp(report.nuclear_mass_source, ci.nuclear_mass_source));
    const double gap = ci.state[2].energy_hartree - ci.state[0].energy_hartree;
    REQUIRE(fabs(gap - exponent * (1.0 + 1.0 / ci.nuclear_mass_me) -
                 (2.0 / 3.0) * sqrt(2.0 * exponent / acos(-1.0))) < 2e-12);
    REQUIRE(aim_atomic_spectrum_response(spectrum, ci.state[0].multiplet_id, 0u, 0.0, 1e-12,
                                         &response) == AIM_OK);
    REQUIRE(!strcmp(response.nuclear_mass_scope, "finite_mass_com_separated_atom") &&
            !response.finite_mass_magnetic_corrections_available &&
            fabs(response.response - 1.0 / (2.0 * exponent * gap)) < 2e-10);
    REQUIRE(aim_atomic_spectrum_response(spectrum, ci.state[0].multiplet_id, 1u, 0.0, 1e-12,
                                         &response) == AIM_ERR_RANGE);
    aim_atomic_spectrum_destroy(spectrum);
    aim_atomic_ci_result_free(&ci);
    return 0;
}

int main(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    if (ctx == NULL) return 1;
    int status = hydrogen_e1(ctx);
    if (status == 0) status = hydrogen_m1_diamagnetic(ctx);
    if (status == 0) status = hydrogen_p_magnetic_tensor(ctx);
    if (status == 0) status = helium_spin_selection(ctx);
    if (status == 0) status = deuterium_e1(ctx);
    aim_ctx_destroy(ctx);
    return status;
}
