/*
 * Source canary for coupled atomic GASSCF against the spherical LS CI oracle.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#ifdef AIM_ATOMIC_GASSCF_CANARY_HOSTED
#include "aim.h"
#else
#include "aim_internal.h"
#endif
#include "aim_test_skip.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#define CANARY_FAIL(...) do { fprintf(stderr, "atomic coupled GASSCF canary: "); \
    fprintf(stderr, __VA_ARGS__); fputc('\n', stderr); return 1; } while (0)
#define CANARY_CASE_FAIL(...) do { fprintf(stderr, "atomic coupled GASSCF canary: "); \
    fprintf(stderr, __VA_ARGS__); fputc('\n', stderr); goto done; } while (0)

static const aim_atomic_spectrum_state *find_ls_root(
    const aim_atomic_ci_result *exact, int32_t l, int32_t two_s, int32_t parity)
{
    if (!exact || !exact->state) return NULL;
    for (int32_t i = 0; i < exact->n_states; ++i) {
        const aim_atomic_spectrum_state *state = exact->state + i;
        if (state->member_index == 0 && state->two_j == -1 && state->l == l &&
            state->two_s == two_s && state->parity == parity && state->solved && state->converged)
            return state;
    }
    return NULL;
}

static int32_t spatial_orbital_count(const aim_wfn_basis_shells *basis)
{
    if (!basis || basis->n_shells < 1 || !basis->angular_momentum) return -1;
    int32_t count = 0;
    for (int32_t shell = 0; shell < basis->n_shells; ++shell) {
        const int32_t l = basis->angular_momentum[shell];
        if (l < 0 || l > AIM_MAX_ANGULAR_MOMENTUM || count > INT32_MAX - (2 * l + 1)) return -1;
        count += 2 * l + 1;
    }
    return count;
}

static int32_t shell_count_l(const aim_wfn_basis_shells *basis, int32_t wanted_l)
{
    if (!basis || !basis->angular_momentum || wanted_l < 0) return -1;
    int32_t count = 0;
    for (int32_t shell = 0; shell < basis->n_shells; ++shell)
        if (basis->angular_momentum[shell] == wanted_l) ++count;
    return count;
}

static int same_basis(const aim_wfn_basis_shells *left, const aim_wfn_basis_shells *right)
{
    if (!left || !right || left->n_shells != right->n_shells ||
        left->n_primitives != right->n_primitives || left->n_shells < 1 || left->n_primitives < 1 ||
        !left->center_index || !right->center_index || !left->angular_momentum || !right->angular_momentum ||
        !left->is_cartesian || !right->is_cartesian || !left->group_index || !right->group_index ||
        !left->coefficients_are_normalized || !right->coefficients_are_normalized ||
        !left->primitive_offsets || !right->primitive_offsets || !left->exponents || !right->exponents ||
        !left->contraction_coefficients || !right->contraction_coefficients) return 0;
    for (int32_t shell = 0; shell < left->n_shells; ++shell)
        if (left->center_index[shell] != right->center_index[shell] ||
            left->angular_momentum[shell] != right->angular_momentum[shell] ||
            left->is_cartesian[shell] != right->is_cartesian[shell] ||
            left->group_index[shell] != right->group_index[shell] ||
            left->coefficients_are_normalized[shell] != right->coefficients_are_normalized[shell] ||
            left->primitive_offsets[shell] != right->primitive_offsets[shell] ||
            left->primitive_offsets[shell + 1] != right->primitive_offsets[shell + 1]) return 0;
    for (int32_t primitive = 0; primitive < left->n_primitives; ++primitive)
        if (left->exponents[primitive] != right->exponents[primitive] ||
            left->contraction_coefficients[primitive] != right->contraction_coefficients[primitive]) return 0;
    return 1;
}

static int check_state_rdms(const aim_wfn *state_wfn, int32_t electrons, int64_t state_id)
{
    aim_rdm_archive *archive = NULL;
    if (!state_wfn || aim_wfn_rdm_archive_copy(state_wfn, &archive) != AIM_OK || !archive) return 0;
    int32_t saw_one = 0, saw_pair = 0;
    for (size_t i = 0; i < aim_rdm_archive_record_count(archive); ++i) {
        aim_rdm_record record;
        if (aim_rdm_archive_record_info(archive, i, &record) != AIM_OK) {
            aim_rdm_archive_destroy(archive);
            return 0;
        }
        if (!record.density_kind || strcmp(record.density_kind, "state_expectation") != 0 ||
            record.bra_state_id != state_id || record.ket_state_id != state_id) continue;
        if (record.rank == 1u) {
            if (record.has_trace && record.has_expected_trace && record.trace_verified &&
                fabs(record.trace_real - (double)electrons) <= 1e-10 && fabs(record.trace_imag) <= 1e-10 &&
                fabs(record.expected_trace_real - (double)electrons) <= 1e-12 &&
                fabs(record.expected_trace_imag) <= 1e-12) saw_one = 1;
        } else if (record.rank == 2u) {
            const double expected = (double)electrons * (double)(electrons - 1);
            if (record.has_trace && record.has_expected_trace && record.trace_verified &&
                fabs(record.trace_real - expected) <= 1e-10 && fabs(record.trace_imag) <= 1e-10 &&
                fabs(record.expected_trace_real - expected) <= 1e-12 &&
                fabs(record.expected_trace_imag) <= 1e-12) saw_pair = 1;
        }
    }
    aim_rdm_archive_destroy(archive);
    return saw_one && saw_pair;
}

static int run_full_active_anchor(aim_ctx *ctx, int32_t electrons, int32_t multiplicity,
                                  int32_t l, int32_t two_s, int32_t parity,
                                  const char *basis_name, const char *label, int require_zero_tangent)
{
    const double z = 2.0, origin[3] = {0.0, 0.0, 0.0};
    aim_atomic_ci_config exact_config = {
        .atomic_number = 2, .n_electrons = electrons, .basis_name = basis_name
    };
    aim_atomic_ci_result exact = {0};
    aim_wfn *seed = NULL;
    aim_gasscf_ensemble_spec *spec = NULL;
    aim_gasscf_ensemble_result *result = NULL;
    int rc = 1;
    if (aim_run_atomic_ci(ctx, &exact_config, &exact) != AIM_OK || !exact.complete_roots ||
        exact.n_det != (int32_t)exact.full_dimension)
        CANARY_CASE_FAIL("%s exact spherical FCI oracle failed or did not span its full determinant space", label);
    const aim_atomic_spectrum_state *target = find_ls_root(&exact, l, two_s, parity);
    if (!target) CANARY_CASE_FAIL("%s LS target (L=%d, 2S=%d, parity=%d) is absent", label,
                                  (int)l, (int)two_s, (int)parity);
    const int32_t n_orb = spatial_orbital_count(&exact.basis);
    if (n_orb < 1 || n_orb > AIM_GASSCF_MAX_ACT_ORBITALS)
        CANARY_CASE_FAIL("%s whole-shell basis has unsupported active size %d", label, (int)n_orb);
    /* The atomic oracle spans both M_S components of a one-electron doublet,
     * so one spatial orbital has two spin-orbital determinants. The selected
     * multiplicity-2 GASSCF sector below fixes M_S and is one-dimensional. */
    if (require_zero_tangent && (n_orb != 1 || exact.full_dimension != 2u || exact.n_det != 2))
        CANARY_CASE_FAIL("%s fixture has unexpected saturated He+ dimensions (norb=%d full=%llu det=%d)",
            label, (int)n_orb, (unsigned long long)exact.full_dimension, (int)exact.n_det);
    double hf_energy = NAN;
    seed = aim_wfn_from_geometry_shells(ctx, 1, &z, origin, 2 - electrons,
                                        multiplicity, &exact.basis, &hf_energy);
    aim_wfn_basis_shells retained = {0};
    if (!seed || !isfinite(hf_energy) || aim_wfn_get_basis_shells(seed, &retained) != AIM_OK ||
        !same_basis(&exact.basis, &retained))
        CANARY_CASE_FAIL("%s native SCF seed did not preserve the exact atomic-CI shell archive", label);
    aim_gasscf_spec common = {0};
    common.n_inactive = 0;
    common.n_gas = 1;
    common.gas_norb[0] = n_orb;
    common.cum_min[0] = electrons;
    common.cum_max[0] = electrons;
    common.max_iterations = 120;
    common.grad_tol = 1e-7;
    const aim_gasscf_state_request request = {
        .has_state_id = 1, .state_id = 100 + electrons,
        .has_multiplicity = 1, .multiplicity = multiplicity,
        .ordinal_kind = AIM_GASSCF_ORDINAL_SECTOR_LOCAL, .ordinal = 0, .ordinal_index_base = 0,
        .raw_weight = 1.0, .selected = 1
    };
    if (aim_gasscf_ensemble_spec_create(&common, 1u, &request, NULL, &spec) != AIM_OK || !spec)
        CANARY_CASE_FAIL("%s exact full-active ensemble request could not be constructed", label);
    aim_gasscf_ensemble_report report = {0};
    result = aim_wfn_run_gasscf_ensemble(ctx, seed, spec, &report);
    aim_gasscf_ensemble_state_info info = {0};
    const aim_wfn *state_wfn = result ? aim_gasscf_ensemble_result_state_wfn(result, 0u) : NULL;
    if (!result || !report.converged || report.status != AIM_OK || !report.has_aggregate_energy ||
        (require_zero_tangent && report.iterations != 0) ||
        aim_gasscf_ensemble_result_state_info(result, 0u, &info) != AIM_OK ||
        !info.solved || !info.converged || info.status != AIM_OK || !info.has_physical_energy ||
        !info.has_s2_expectation || !state_wfn || !check_state_rdms(state_wfn, electrons, info.state_id)) {
        fprintf(stderr, "atomic coupled GASSCF canary: %s full-active solve: status=%d iterations=%d detail=%s\n",
                label, (int)report.status, (int)report.iterations, report.detail);
        goto done;
    }
    if (!info.has_multiplicity || info.multiplicity != multiplicity ||
        fabs(info.s2_expectation - 0.25 * (double)(multiplicity * multiplicity - 1)) > 1e-9 ||
        fabs(info.physical_energy_hartree - target->energy_hartree) > 2e-8 ||
        fabs(report.aggregate_energy_hartree - target->energy_hartree) > 2e-8) {
        fprintf(stderr, "atomic coupled GASSCF canary: %s full-active mismatch: FCI %.15f, GASSCF %.15f, S2 %.12f\n",
                label, target->energy_hartree, info.physical_energy_hartree, info.s2_expectation);
        goto done;
    }
    printf("ATOMIC_GASSCF_CANARY label=%s Z=2 electrons=%d basis=%s full_active=%d full_det=%llu "
           "zero_tangent=%d LS=(L%d,2S%d,parity%+d) E_FCI=%.15f E_joint=%.15f scf_seed=%.15f\n",
           label, (int)electrons, basis_name, (int)n_orb, (unsigned long long)exact.full_dimension,
           require_zero_tangent,
           (int)l, (int)two_s, (int)parity, target->energy_hartree,
           info.physical_energy_hartree, hf_energy);
    rc = 0;
done:
    aim_gasscf_ensemble_result_destroy(result);
    aim_gasscf_ensemble_spec_destroy(spec);
    aim_wfn_destroy(seed);
    aim_atomic_ci_result_free(&exact);
    return rc;
}

static int run_radial_cas(aim_ctx *ctx)
{
    const double z = 2.0, origin[3] = {0.0, 0.0, 0.0};
    const aim_atomic_ci_config exact_config = {
        .atomic_number = 2, .n_electrons = 2, .basis_name = "aug-cc-pvdz"
    };
    aim_atomic_ci_result exact = {0};
    aim_wfn *seed = NULL;
    aim_gasscf_ensemble_spec *spec = NULL;
    aim_gasscf_ensemble_result *result = NULL;
    aim_gasscf_ensemble_symmetry_catalog *catalog = NULL;
#ifndef AIM_ATOMIC_GASSCF_CANARY_HOSTED
    int64_t hvp_calls = 0, explicit_calls = 0, symmetry_calls = 0;
    int32_t saw_orbital = 0, saw_ci = 0, saw_subgroup = 0, saw_parent_mixing = 0;
    double hvp_defect = INFINITY, explicit_defect = INFINITY, masked_effect = 0.0, symmetry_defect = INFINITY;
#endif
    int32_t rc = 1;
    if (aim_run_atomic_ci(ctx, &exact_config, &exact) != AIM_OK || !exact.complete_roots ||
        exact.n_det != (int32_t)exact.full_dimension)
        CANARY_CASE_FAIL("aug-cc-pVDZ exact two-electron oracle did not solve complete FCI");
    const aim_atomic_spectrum_state *target = find_ls_root(&exact, 0, 0, 1);
    const int32_t n_orb = spatial_orbital_count(&exact.basis);
    if (!target || n_orb != 9 || exact.basis.n_shells != 5 ||
        shell_count_l(&exact.basis, 0) != 3 || shell_count_l(&exact.basis, 1) != 2)
        CANARY_CASE_FAIL("aug-cc-pVDZ helium basis/ground LS oracle changed (norb=%d, shells=%d)",
                    (int)n_orb, (int)exact.basis.n_shells);
    double hf_energy = NAN;
    seed = aim_wfn_from_geometry_shells(ctx, 1, &z, origin, 0, 1, &exact.basis, &hf_energy);
    aim_wfn_basis_shells retained = {0};
    if (!seed || !isfinite(hf_energy) || aim_wfn_get_basis_shells(seed, &retained) != AIM_OK ||
        !same_basis(&exact.basis, &retained))
        CANARY_CASE_FAIL("radial He seed changed the exact FCI source-basis shell map");
    aim_gasscf_spec common = {0};
    common.multiplicity = 1;
    common.n_inactive = 0;
    common.n_gas = 1;
    common.gas_norb[0] = 2;
    common.cum_min[0] = 2;
    common.cum_max[0] = 2;
    common.max_iterations = 200;
    common.grad_tol = 1e-7;
    if (aim_gasscf_ensemble_symmetry_catalog_create_for_spec(ctx, seed, &common, &catalog) != AIM_OK ||
        !catalog || aim_gasscf_ensemble_symmetry_catalog_operation_count(catalog) != 48 ||
        !aim_gasscf_ensemble_symmetry_catalog_parent_group(catalog) ||
        strcmp(aim_gasscf_ensemble_symmetry_catalog_parent_group(catalog), "Oh") != 0) {
        CANARY_CASE_FAIL("radial CAS(2,2) did not retain the certified finite Oh active-space frame: %s",
                    aim_last_error_detail());
    }
    common.multiplicity = 0;
    const aim_gasscf_state_request request = {
        .has_state_id = 1, .state_id = 202,
        .has_multiplicity = 1, .multiplicity = 1,
        .ordinal_kind = AIM_GASSCF_ORDINAL_SECTOR_LOCAL, .ordinal = 0, .ordinal_index_base = 0,
        .raw_weight = 1.0, .selected = 1
    };
    if (aim_gasscf_ensemble_spec_create(&common, 1u, &request, NULL, &spec) != AIM_OK || !spec)
        CANARY_CASE_FAIL("radial CAS(2,2) ensemble request could not be constructed");
    aim_gasscf_ensemble_report report = {0};
#ifndef AIM_ATOMIC_GASSCF_CANARY_HOSTED
    aim_gasscf_test_hvp_reference_verify_begin(ctx);
#endif
    result = aim_wfn_run_gasscf_ensemble(ctx, seed, spec, &report);
#ifndef AIM_ATOMIC_GASSCF_CANARY_HOSTED
    const int32_t verify_rc = aim_gasscf_test_hvp_reference_verify_end(
        ctx, &hvp_calls, &hvp_defect, &saw_orbital, &saw_ci,
        &explicit_calls, &explicit_defect, &masked_effect, &saw_subgroup, &saw_parent_mixing,
        &symmetry_calls, &symmetry_defect);
#endif
    aim_gasscf_ensemble_state_info info = {0};
    const aim_wfn *state_wfn = result ? aim_gasscf_ensemble_result_state_wfn(result, 0u) : NULL;
    if (!result || report.status != AIM_OK || !report.converged || report.iterations < 1 ||
        report.n_active_orbitals != 2 || report.n_active_electrons != 2 ||
        !report.has_orbital_grad_max || report.orbital_grad_max > common.grad_tol ||
        aim_gasscf_ensemble_result_state_info(result, 0u, &info) != AIM_OK || !info.solved ||
        !info.converged || info.status != AIM_OK || !info.has_physical_energy ||
        !info.has_s2_expectation || fabs(info.s2_expectation) > 1e-9 || !state_wfn ||
        !check_state_rdms(state_wfn, 2, info.state_id)) {
        fprintf(stderr, "atomic coupled GASSCF canary: radial CAS(2,2) failed: status=%d iterations=%d "
                "gradient=%.3e detail=%s\n", (int)report.status, (int)report.iterations,
                report.orbital_grad_max, report.detail);
        goto done;
    }
#ifndef AIM_ATOMIC_GASSCF_CANARY_HOSTED
    if (verify_rc != AIM_OK || hvp_calls < 1 || !saw_orbital || !saw_ci || hvp_defect > 2e-10 ||
        symmetry_calls < 1 || symmetry_defect > 2e-8) {
        fprintf(stderr, "atomic coupled GASSCF canary: radial analytic HVP proof incomplete: status=%d "
                "calls=%lld orbital=%d CI=%d defect=%.3e symmetry=%lld/%.3e\n",
                (int)verify_rc, (long long)hvp_calls, (int)saw_orbital, (int)saw_ci,
                hvp_defect, (long long)symmetry_calls, symmetry_defect);
        goto done;
    }
#endif
    if (info.physical_energy_hartree < target->energy_hartree - 2e-8 ||
        info.physical_energy_hartree > hf_energy + 2e-8) {
        fprintf(stderr, "atomic coupled GASSCF canary: radial CAS energy violates finite-basis variational bounds "
                "(FCI %.15f, GASSCF %.15f, RHF %.15f)\n", target->energy_hartree,
                info.physical_energy_hartree, hf_energy);
        goto done;
    }
#ifndef AIM_ATOMIC_GASSCF_CANARY_HOSTED
    printf("ATOMIC_GASSCF_CANARY label=He-radial CAS=2,2 basis=aug-cc-pvdz active_frame=Oh operations=48 "
           "complete_s_radial_shells=3 external_same_irrep_virtual=1 "
           "E_FCI=%.15f E_joint=%.15f E_RHF=%.15f iterations=%d gradient=%.3e "
           "HVP=%lld/%.3e orbital=%d CI=%d symmetry=%lld/%.3e\n",
           target->energy_hartree, info.physical_energy_hartree, hf_energy, (int)report.iterations,
           report.orbital_grad_max, (long long)hvp_calls, hvp_defect, (int)saw_orbital, (int)saw_ci,
           (long long)symmetry_calls, symmetry_defect);
#else
    printf("ATOMIC_GASSCF_CANARY label=He-radial CAS=2,2 basis=aug-cc-pvdz active_frame=Oh operations=48 "
           "complete_s_radial_shells=3 external_same_irrep_virtual=1 "
           "E_FCI=%.15f E_joint=%.15f E_RHF=%.15f iterations=%d gradient=%.3e "
           "public_states=1 RDM=verified hosted=1\n",
           target->energy_hartree, info.physical_energy_hartree, hf_energy, (int)report.iterations,
           report.orbital_grad_max);
#endif
    rc = 0;
done:
    aim_gasscf_ensemble_result_destroy(result);
    aim_gasscf_ensemble_spec_destroy(spec);
    aim_gasscf_ensemble_symmetry_catalog_destroy(catalog);
    aim_wfn_destroy(seed);
    aim_atomic_ci_result_free(&exact);
    return rc;
}

static int run_oh_triplet_p(aim_ctx *ctx)
{
    const double z = 2.0, origin[3] = {0.0, 0.0, 0.0};
    const aim_atomic_ci_config exact_config = {
        .atomic_number = 2, .n_electrons = 2, .basis_name = "cc-pvdz"
    };
    aim_atomic_ci_result exact = {0};
    aim_wfn *seed = NULL;
    aim_gasscf_ensemble_symmetry_catalog *catalog = NULL;
    aim_gasscf_ensemble_spec *spec = NULL;
    aim_gasscf_ensemble_result *result = NULL;
    int rc = 1;
    if (aim_run_atomic_ci(ctx, &exact_config, &exact) != AIM_OK || !exact.complete_roots ||
        exact.n_det != (int32_t)exact.full_dimension)
        CANARY_CASE_FAIL("triplet-P exact spherical FCI oracle failed");
    const aim_atomic_spectrum_state *target = find_ls_root(&exact, 1, 2, -1);
    if (!target) CANARY_CASE_FAIL("exact He cc-pVDZ oracle does not contain the LS triplet-P multiplet");
    const int32_t n_orb = spatial_orbital_count(&exact.basis);
    double hf_energy = NAN;
    /* The singlet HF frame supplies a complete spherical basis for the exact triplet partner request. */
    seed = aim_wfn_from_geometry_shells(ctx, 1, &z, origin, 0, 1, &exact.basis, &hf_energy);
    if (!seed || !isfinite(hf_energy) || aim_gasscf_ensemble_symmetry_catalog_create(ctx, seed, &catalog) != AIM_OK ||
        !catalog || aim_gasscf_ensemble_symmetry_catalog_operation_count(catalog) != 48 ||
        !aim_gasscf_ensemble_symmetry_catalog_parent_group(catalog) ||
        strcmp(aim_gasscf_ensemble_symmetry_catalog_parent_group(catalog), "Oh") != 0)
        CANARY_CASE_FAIL("He shell seed did not expose a complete finite Oh catalog: %s", aim_last_error_detail());
    aim_gasscf_ensemble_symmetry_identity identity = {0};
    int32_t candidates = 0;
    /* The public irrep token is opaque, not the conventional label T1u.
     * aim_sym_rep_create seeds the Cartesian spatial representation directly
     * after the trivial irrep; for O_h that irreducible vector is T1u (L=1,
     * odd parity), the exact identity selected by the atomic LS oracle. */
    for (size_t i = 0; i < aim_gasscf_ensemble_symmetry_catalog_irrep_count(catalog); ++i) {
        aim_gasscf_ensemble_symmetry_identity current = {0};
        if (aim_gasscf_ensemble_symmetry_catalog_identity(catalog, i, &current) != AIM_OK)
            CANARY_CASE_FAIL("Oh triplet identity lookup failed at index %zu", i);
        if (i == 1u &&
            current.irrep_dimension == 3 && current.partner_count == 3 && current.component_count == 3 &&
            current.symmetry_group && strcmp(current.symmetry_group, "Oh") == 0) {
            identity = current;
            ++candidates;
        }
    }
    if (candidates != 1)
        CANARY_CASE_FAIL("He cc-pVDZ basis must expose exactly one complete 3D Oh orbital identity, found %d",
                    (int)candidates);
    aim_gasscf_spec common = {0};
    common.n_inactive = 0;
    common.n_gas = 1;
    common.gas_norb[0] = n_orb;
    common.cum_min[0] = 2;
    common.cum_max[0] = 2;
    common.max_iterations = 120;
    common.grad_tol = 1e-7;
    aim_gasscf_state_request request[3] = {{0}};
    for (int32_t component = 0; component < 3; ++component) {
        request[component] = (aim_gasscf_state_request){
            .has_state_id = 1, .state_id = 300 + component,
            .has_multiplicity = 1, .multiplicity = 3,
            .symmetry_group = identity.symmetry_group,
            .symmetry_fingerprint = identity.symmetry_fingerprint,
            .irrep = identity.irrep, .irrep_dimension = 3, .irrep_component = component,
            .ordinal_kind = AIM_GASSCF_ORDINAL_SECTOR_LOCAL, .ordinal = 0, .ordinal_index_base = 0,
            .raw_weight = 1.0, .selected = component == 0
        };
    }
    const aim_gasscf_ensemble_options options = {.require_symmetry_restored = 1};
    if (aim_gasscf_ensemble_spec_create(&common, 3u, request, &options, &spec) != AIM_OK || !spec)
        CANARY_CASE_FAIL("complete Oh triplet partner request did not satisfy equal-weight closure");
    aim_gasscf_ensemble_report report = {0};
    result = aim_wfn_run_gasscf_ensemble(ctx, seed, spec, &report);
    if (!result || report.status != AIM_OK || !report.converged || !report.symmetry_restored ||
        report.n_states != 3u || report.n_active_orbitals != n_orb || report.n_active_electrons != 2) {
        fprintf(stderr, "atomic coupled GASSCF canary: complete finite Oh triplet-P bundle failed: "
                "status=%d converged=%d restored=%d detail=%s\n", (int)report.status,
                (int)report.converged, (int)report.symmetry_restored, report.detail);
        goto done;
    }
    for (size_t component = 0; component < 3u; ++component) {
        aim_gasscf_ensemble_state_info info = {0};
        const aim_wfn *state_wfn = aim_gasscf_ensemble_result_state_wfn(result, component);
        if (aim_gasscf_ensemble_result_state_info(result, component, &info) != AIM_OK ||
            !info.solved || !info.converged || info.status != AIM_OK || !info.has_physical_energy ||
            !info.has_s2_expectation || info.state_id != 300 + (int64_t)component ||
            !info.has_multiplicity || info.multiplicity != 3 || info.irrep_dimension != 3 ||
            info.irrep_component != (int32_t)component || !info.resolved_symmetry_group ||
            strcmp(info.resolved_symmetry_group, "Oh") != 0 || !info.resolved_irrep ||
            strcmp(info.resolved_irrep, identity.irrep) != 0 || !info.resolved_symmetry_fingerprint ||
            strcmp(info.resolved_symmetry_fingerprint, identity.symmetry_fingerprint) != 0 ||
            !info.has_resolved_sector_ordinal || info.resolved_sector_ordinal != 0 ||
            fabs(info.normalized_weight - 1.0 / 3.0) > 2e-14 ||
            fabs(info.s2_expectation - 2.0) > 1e-9 ||
            fabs(info.physical_energy_hartree - target->energy_hartree) > 2e-8 ||
            !state_wfn || !check_state_rdms(state_wfn, 2, info.state_id)) {
            fprintf(stderr, "atomic coupled GASSCF canary: Oh component %zu did not match exact LS ^3P "
                    "root %lld at %.15f Ha\n", component, (long long)target->state_id,
                    target->energy_hartree);
            goto done;
        }
    }
    printf("ATOMIC_GASSCF_CANARY label=He-triplet-P basis=cc-pvdz group=Oh finite_operations=48 "
           "irrep_dimension=3 partners=3 weights=1/3 LS_oracle=(L1,2S2,parity-1) "
           "E_FCI=%.15f. Claim scope is finite Oh partner closure only; no O(3) or KR/Jpi certification.\n",
           target->energy_hartree);
    rc = 0;
done:
    aim_gasscf_ensemble_result_destroy(result);
    aim_gasscf_ensemble_spec_destroy(spec);
    aim_gasscf_ensemble_symmetry_catalog_destroy(catalog);
    aim_wfn_destroy(seed);
    aim_atomic_ci_result_free(&exact);
    return rc;
}

int main(int argc, char **argv)
{
    if (aim_test_experimental_skipped(
            "native coupled atomic GASSCF canary; set AIM_RUN_EXPERIMENTAL=1 to run"))
        return aim_test_status(0);
    const int radial_only = argc == 2 && strcmp(argv[1], "radial") == 0;
    if (argc > 2 || (argc == 2 && !radial_only))
        CANARY_FAIL("expected no argument or the radial case name");
    if (!aim_test_serial_openblas()) return 1;
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    if (!ctx) CANARY_FAIL("context construction failed");
    if (aim_ctx_set_param_str(ctx, "sym.mode", "auto", NULL, 0) != AIM_OK) {
        aim_ctx_destroy(ctx);
        CANARY_FAIL("automatic finite symmetry mode could not be selected");
    }
    int rc = radial_only ? run_radial_cas(ctx) :
        run_full_active_anchor(ctx, 1, 2, 0, 1, 1, "sto-3g", "He-plus-saturated-doublet-S", 1);
    if (rc == 0 && !radial_only)
        rc = run_full_active_anchor(ctx, 1, 2, 0, 1, 1, "cc-pvdz", "He-plus-doublet-S", 0);
    if (rc == 0 && !radial_only)
        rc = run_full_active_anchor(ctx, 2, 1, 0, 0, 1, "cc-pvdz", "He-singlet-S", 0);
    if (rc == 0 && !radial_only) rc = run_radial_cas(ctx);
    if (rc == 0 && !radial_only) rc = run_oh_triplet_p(ctx);
    aim_ctx_destroy(ctx);
    return rc;
}
