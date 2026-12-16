/*
 * test_rdm_archive.c — Checks canonical RDM contractions and basis extents.
 *
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

static int expect(int condition, const char *message)
{
    if (!condition) fprintf(stderr, "FAIL: %s\n", message);
    return condition;
}

static size_t offset4(size_t a, size_t b, size_t c, size_t d)
{
    return ((a * 2u + b) * 2u + c) * 2u + d;
}

static int check_active_pair(void)
{
    const double z[] = {2.0}, xyz[] = {0.0, 0.0, 0.0};
    const int32_t centers[] = {0, 0}, powers[] = {0, 0, 0, 1, 0, 0};
    const double exponents[] = {1.0, 1.0}, occupations[] = {1.0, 1.0};
    const double norm = pow(2.0 / 3.14159265358979323846, 0.75);
    const double coeff[] = {norm, 0.0, 0.0, 2.0 * norm};
    const double bad_coeff[] = {norm, 0.0, 0.0, norm};
    const double d[] = {1.0, 0.0, 0.0, 1.0};
    const double d_asymmetric[] = {1.0, 0.125, 0.0, 1.0};
    double pair[16] = {0.0}, wrong_state[16] = {0.0};
    pair[offset4(0, 0, 1, 1)] = pair[offset4(1, 1, 0, 0)] = 0.5;
    wrong_state[offset4(0, 0, 0, 0)] = 2.0;
    double ortho_err = 0.0;
    int32_t repaired = 0, st = AIM_OK, tier = AIM_XC_NONE;
    aim_wfn *w = aim_wfn_create_raw_prims(1, z, xyz, 2, centers, NULL, powers, exponents,
                                          2, occupations, coeff, NULL, 0, &ortho_err, &repaired, &st);
    if (!expect(w != NULL && st == AIM_OK, "construct two orthonormal active orbitals")) {
        aim_wfn_destroy(w);
        return 0;
    }
    int ok = expect(aim_wfn_set_active_2rdm(w, 0, NULL, 2, NULL, coeff, d, wrong_state) == AIM_ERR_UNSUPPORTED,
                    "refuse a pair tensor with the correct trace and the wrong one-particle contraction") &&
             expect(aim_wfn_xc_info(w, &tier, NULL, NULL) == AIM_OK && tier == AIM_XC_UNAVAILABLE,
                    "unmatched RDMs cannot enable exact pair density") &&
             expect(aim_wfn_set_active_2rdm(w, 0, NULL, 2, NULL, coeff, d_asymmetric, pair) == AIM_ERR_UNSUPPORTED,
                    "refuse a non-Hermitian active 1-RDM") &&
             expect(aim_wfn_set_active_2rdm(w, 0, NULL, 2, NULL, bad_coeff, d, pair) == AIM_ERR_UNSUPPORTED,
                    "refuse a matching contraction in a nonorthonormal reference") &&
             expect(aim_wfn_set_active_2rdm(w, 0, NULL, 2, NULL, coeff, d, pair) == AIM_OK,
                    "accept and normalize a matching half-trace active 2-RDM") &&
             expect(aim_wfn_xc_info(w, &tier, NULL, NULL) == AIM_OK && tier == AIM_XC_EXACT_2RDM,
                    "matched RDMs enable exact pair density");
    aim_wfn_destroy(w);
    return ok;
}

int main(void)
{
    if (!check_active_pair()) return 1;
    aim_rdm_archive *archive = NULL;
    aim_rdm_state state;
    aim_rdm_basis_root root;
    aim_rdm_record record;
    aim_rdm_record stored;
    aim_rdm_record one_body;
    aim_rdm_wfx_link link;
    uint64_t dimensions[4] = {2u, 2u, 2u, 2u};
    uint64_t one_body_dimensions[2] = {2u, 2u};
    const char *species[4] = {"electron", "electron", "electron", "electron"};
    const char *one_body_species[2] = {"electron", "electron"};
    const char *basis[4] = {"orthonormal", "orthonormal", "orthonormal", "orthonormal"};
    const char *one_body_basis[2] = {"orthonormal", "orthonormal"};
    const char *spin[4] = {NULL, NULL, NULL, NULL};
    const char *one_body_spin[2] = {NULL, NULL};
    double tensor[16] = {0.0};
    double one_body_tensor[4] = {1.0, 0.0, 0.0, 1.0};

    tensor[offset4(0u, 1u, 0u, 1u)] = 1.0;
    tensor[offset4(1u, 0u, 1u, 0u)] = 1.0;
    tensor[offset4(0u, 1u, 1u, 0u)] = -1.0;
    tensor[offset4(1u, 0u, 0u, 1u)] = -1.0;

    memset(&state, 0, sizeof(state));
    state.state_id = 0;
    state.solved = 1;
    state.converged = 1;
    state.selected = 1;

    root.basis_id = "orthonormal";
    root.n_functions = 2u;

    memset(&record, 0, sizeof(record));
    record.record_id = 7;
    record.bra_state_id = 0;
    record.ket_state_id = 0;
    record.rank = 2u;
    record.n_axes = 4u;
    record.species_by_axis = species;
    record.basis_by_axis = basis;
    record.spin_component_by_axis = spin;
    record.dimensions = dimensions;
    record.value_count = 16u;
    record.real_values = tensor;
    record.density_kind = "CI_UNRELAXED";
    record.normalization = "particle_counting";
    record.basis_scope = "full";
    record.representation = "real";
    record.index_convention = AIM_RDM_INDEX_CANONICAL_V1;
    record.metric_convention = AIM_RDM_METRIC_ORTHONORMAL_DELTA;
    record.has_expected_trace = 1;
    record.expected_trace_real = 2.0;
    record.trace_tolerance = 1.0e-12;

    if (!expect(aim_rdm_archive_create(&archive) == AIM_OK, "create RDM archive") ||
        !expect(aim_rdm_archive_add_state(archive, &state) == AIM_OK, "add selected state") ||
        !expect(aim_rdm_archive_add_basis_root(archive, &root) == AIM_OK, "add two-function basis")) {
        aim_rdm_archive_destroy(archive);
        return 1;
    }

    record.record_id = -1;
    if (!expect(aim_rdm_archive_add_record(archive, &record) == AIM_ERR_ARG,
                "tensor record IDs cannot use reserved negative sentinels")) {
        aim_rdm_archive_destroy(archive);
        return 1;
    }

    record.record_id = 8;
    record.metric_convention = "externally_verified_nonorthogonal";
    record.has_trace = 1;
    record.trace_real = 2.0;
    record.trace_imag = 0.0;
    record.trace_verified = 1;
    dimensions[3] = 1u;
    record.value_count = 8u;
    if (!expect(aim_rdm_archive_add_record(archive, &record) == AIM_ERR_ARG,
                "every tensor axis extent matches its registered basis")) {
        aim_rdm_archive_destroy(archive);
        return 1;
    }
    record.metric_convention = AIM_RDM_METRIC_ORTHONORMAL_DELTA;
    record.has_trace = 0;
    record.trace_real = 0.0;
    record.trace_imag = 0.0;
    record.trace_verified = 0;
    dimensions[3] = 2u;
    record.value_count = 16u;

    species[2] = "proton";
    if (!expect(aim_rdm_archive_add_record(archive, &record) == AIM_ERR_ARG,
                "each annihilation axis retains its corresponding particle species")) {
        aim_rdm_archive_destroy(archive);
        return 1;
    }
    species[2] = "electron";

    record.record_id = 8;
    record.expected_trace_real = 1.0;
    if (!expect(aim_rdm_archive_add_record(archive, &record) == AIM_ERR_RANGE,
                "reject a rank-2 trace other than the determinant value +2")) {
        aim_rdm_archive_destroy(archive);
        return 1;
    }
    record.expected_trace_real = 2.0;
    record.record_id = 9;
    if (!expect(aim_rdm_archive_add_record(archive, &record) == AIM_OK,
                "canonical rank-2 particle-counting trace is +2") ||
        !expect(aim_rdm_archive_record_info(archive, 0u, &stored) == AIM_OK &&
                stored.has_trace && fabs(stored.trace_real - 2.0) < 1.0e-14,
                "archive records the verified +2 trace")) {
        aim_rdm_archive_destroy(archive);
        return 1;
    }

    one_body = record;
    one_body.record_id = 10;
    one_body.rank = 1u;
    one_body.n_axes = 2u;
    one_body.species_by_axis = one_body_species;
    one_body.basis_by_axis = one_body_basis;
    one_body.spin_component_by_axis = one_body_spin;
    one_body.dimensions = one_body_dimensions;
    one_body.value_count = 4u;
    one_body.real_values = one_body_tensor;
    one_body.density_kind = "PRIMARY_ORBITALS";
    one_body.expected_trace_real = 2.0;
    if (!expect(aim_rdm_archive_add_record(archive, &one_body) == AIM_OK,
                "add rank-1 density record")) {
        aim_rdm_archive_destroy(archive);
        return 1;
    }
    link.state_id = 0;
    link.record_id = 10;
    link.rank = 1u;
    link.wfx_ordinal = 1;
    link.density_kind = "PRIMARY_ORBITALS";
    link.storage = "PRIMARY_ORBITALS";
    if (!expect(aim_rdm_archive_add_wfx_link(archive, &link) == AIM_ERR_ARG,
                "primary-orbital links cannot reference tensor record IDs")) {
        aim_rdm_archive_destroy(archive);
        return 1;
    }
    link.record_id = -1;
    if (!expect(aim_rdm_archive_add_wfx_link(archive, &link) == AIM_OK,
                "selected primary orbital link uses the reserved -1 sentinel")) {
        aim_rdm_archive_destroy(archive);
        return 1;
    }

    aim_rdm_archive_destroy(archive);
    return 0;
}
