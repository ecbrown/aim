/*
 * test_gasscf_export.c — State versus ensemble density and archive controls
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_gasscf_export_internal.h"

#define CHECK(test) do { if (!(test)) { \
    fprintf(stderr, "GASSCF export check failed at line %d: %s\n", __LINE__, #test); \
    goto fail; \
} } while (0)

/* At the midpoint of this symmetric pair of normalized s Gaussians only g
 * survives. Inspect the actual separable pair modes, independently of the
 * archived 2-RDM. The two-electron triplet has zero coincident density. */
static double midpoint_pair(const aim_wfn *w)
{
    const double ao = pow(2.0 / AIM_PI, 0.75) * exp(-0.25);
    const double *d = w->dm1_ao;
    const double rho = (d[0] + d[1] + d[2] + d[3]) * ao * ao;
    double pair = rho * rho;
    for (int32_t m = 0; m < w->n_xc_modes; ++m) {
        double buf[4];
        const double *v = aim_wfn_xc_mode_dense(w, m, buf);
        if (!v) return NAN;
        double value = (v[0] + v[1] + v[2] + v[3]) * ao * ao;
        pair += w->xc_lambdas[m] * value * value;
    }
    return pair;
}

int main(void)
{
    /* Synthetic solver outputs. The three orthogonal CSFs are g^2, gα uα,
     * and u^2. Energy labels exercise provenance only. No electronic
     * structure or multiplet certification is inferred from this fixture. */
    const char *path = "test-gasscf-export.wfx";
    aim_wfn *seed = NULL, *roots[3] = {NULL}, *mix = NULL, *bad = NULL;
    aim_gasscf_ensemble_spec *spec = NULL;
    aim_gasscf_ensemble_result *result = NULL;
    aim_rdm_archive *archive = NULL;
    const double xyz[6] = {0,0,-0.5, 0,0,0.5}, Z[2] = {1,1};
    const int32_t center[2] = {0,1}, l[2] = {0,0}, np[2] = {1,1};
    const double alpha[2] = {1,1}, coeff[2] = {1,1}, occ[2] = {2,0};
    double g = 1.0 / sqrt(2.0 * (1.0 + exp(-0.5)));
    double u = 1.0 / sqrt(2.0 * (1.0 - exp(-0.5)));
    double C[4] = {g,g,u,-u};
    seed = aim_wfn_create_gto(2, Z, xyz, 2, center, l, np, alpha, coeff, 0, 1, 2, occ, C);
    CHECK(seed);
    const int64_t ids[] = {1,0,17};
    const double weights[] = {3,1,0}, energies[] = {-1,-0.5,0.25};
    aim_gasscf_state_request req[3] = {0};
    aim_gasscf_ensemble_state_output states[3] = {0};
    aim_gasscf_ensemble_report report = {
        .n_states = 3, .n_active_orbitals = 2, .n_active_electrons = 2,
        .converged = 1, .symmetry_restored = 1, .has_aggregate_energy = 1,
        .aggregate_energy_hartree = -0.875, .has_orbital_objective = 1, .orbital_objective_hartree = -0.75
    };
    for (size_t i = 0; i < 3; ++i) {
        int32_t two_s = i == 1 ? 2 : 0;
        req[i] = (aim_gasscf_state_request){
            .has_state_id = 1, .state_id = ids[i], .has_multiplicity = 1, .multiplicity = two_s + 1,
            .symmetry_group = "Dinfh", .symmetry_fingerprint = "synthetic-frame",
            .irrep = i == 1 ? "synthetic-Sigma-u+" : "synthetic-Sigma-g+",
            .irrep_dimension = 1, .irrep_component = 0,
            .ordinal_kind = AIM_GASSCF_ORDINAL_SECTOR_LOCAL, .ordinal = i == 2 ? 1 : 0,
            .raw_weight = weights[i], .selected = i == 2
        };
        states[i] = (aim_gasscf_ensemble_state_output){
            .request_index = i, .two_spin_S = two_s,
            .symmetry_group = req[i].symmetry_group, .symmetry_fingerprint = req[i].symmetry_fingerprint,
            .irrep = req[i].irrep, .irrep_dimension = 1, .irrep_component = 0,
            .has_resolved_sector_ordinal = 1, .resolved_sector_ordinal = req[i].ordinal,
            .raw_weight = weights[i], .normalized_weight = weights[i] / 4.0,
            .has_physical_energy = 1, .physical_energy_hartree = energies[i],
            .has_solver_root_value = 1, .solver_root_value_hartree = energies[i] + 0.125,
            .solved = 1, .converged = 1, .has_s2_expectation = 1, .s2_expectation = two_s
        };
    }
    const aim_gasscf_ensemble_options options = {.require_symmetry_restored = 1};
    CHECK(aim_gasscf_ensemble_spec_create(NULL, 3, req, &options, &spec) == AIM_OK);
    const double one[3][4] = {{2,0,0,0}, {1,0,0,1}, {0,0,0,2}};
    const double spin[3][4] = {{0}, {1,0,0,1}, {0}};
    const double pair[3][16] = {
        {2}, {[3]=1, [12]=1, [6]=-1, [9]=-1}, {[15]=2}
    };
    const double avg1[4] = {1.75,0,0,0.25};
    double avg2[16] = {1.5, [3]=0.25, [12]=0.25, [6]=-0.25, [9]=-0.25};
    double g0 = 2.0 * g * pow(2.0 / AIM_PI, 0.75) * exp(-0.25);
    for (size_t i = 0; i < 3; ++i) {
        CHECK(aim_gasscf_export_wfn(seed, spec, states, &report, i, C, one[i], spin[i], pair[i],
                                    &roots[i]) == AIM_OK);
        aim_wfx_state_identity identity;
        CHECK(aim_wfn_get_wfx_state_identity(roots[i], &identity) == AIM_OK);
        CHECK(identity.state_id == ids[i] && identity.selected && identity.ensemble_member &&
              identity.has_ensemble_weight && identity.ensemble_weight == weights[i] &&
              identity.energy_hartree == energies[i] && !identity.has_native_root &&
              strcmp(identity.symmetry, req[i].irrep) == 0 && strstr(identity.state_label, "fp=synthetic-frame"));
        int32_t two_s;
        double s2;
        CHECK(aim_wfn_get_spin_1rdm(roots[i], &two_s, &s2, 0, NULL) == AIM_OK &&
              two_s == states[i].two_spin_S && s2 == states[i].s2_expectation);
        CHECK(fabs(midpoint_pair(roots[i]) - (i == 0 ? 2.0 * pow(g0, 4) : 0.0)) < 1e-11);
    }
    CHECK(aim_gasscf_export_wfn(seed, spec, states, &report, SIZE_MAX, C, avg1, NULL, avg2, &mix) == AIM_OK);
    CHECK(aim_wfn_get_spin_1rdm(mix, NULL, NULL, 0, NULL) == AIM_ERR_UNSUPPORTED);
    CHECK(fabs(midpoint_pair(mix) - 1.5 * pow(g0, 4)) < 1e-11);
    CHECK(fabs(mix->no_occ[0] - 1.75) < 1e-13 && fabs(mix->no_occ[1] - 0.25) < 1e-13);
    CHECK(aim_gasscf_export_check_average(spec, roots, mix) == AIM_OK);
    CHECK(!mix->pair_unavailable && mix->xc_tier == AIM_XC_EXACT_2RDM);
    aim_wfx_state_identity identity;
    CHECK(aim_wfn_get_wfx_state_identity(mix, &identity) == AIM_OK && identity.state_id == 2 &&
          identity.selected && !identity.has_multiplicity && !identity.has_ensemble_weight &&
          !identity.ensemble_member && identity.energy_hartree == report.aggregate_energy_hartree);

    report.symmetry_restored = 0;
    CHECK(aim_gasscf_export_wfn(seed, spec, states, &report, SIZE_MAX, C, avg1, NULL, avg2, &bad)
          == AIM_ERR_UNSUPPORTED && !bad);
    report.symmetry_restored = 1;
    /* Replace the gu triplet by its open-shell singlet. Both traces and
     * the entire spin-free 1-RDM still agree. Only the pair check fails. */
    avg2[6] = avg2[9] = 0.25;
    CHECK(aim_gasscf_export_wfn(seed, spec, states, &report, SIZE_MAX, C, avg1, NULL, avg2, &bad) == AIM_OK);
    CHECK(aim_gasscf_export_check_average(spec, roots, bad) == AIM_ERR_PRECISION);
    aim_wfn_destroy(bad);
    bad = NULL;
    avg2[6] = avg2[9] = -0.25;
    for (size_t j = 0; j < 16; ++j) avg2[j] *= 0.5;
    CHECK(aim_gasscf_export_wfn(seed, spec, states, &report, SIZE_MAX, C, avg1, NULL, avg2, &bad)
          != AIM_OK && !bad);
    CHECK(aim_gasscf_export_wfn(seed, spec, states, &report, 1, C, one[1], spin[0], pair[1], &bad)
          != AIM_OK && !bad);
    result = aim_gasscf_ensemble_result_create_owned(spec, states, roots, mix, &report);
    CHECK(result);
    mix = NULL;
    memset(roots, 0, sizeof(roots));
    aim_wfn_destroy(seed);
    seed = NULL;
    aim_gasscf_ensemble_spec_destroy(spec);
    spec = NULL;
    memset(C, 0, sizeof(C));
    aim_gasscf_ensemble_state_info spectator;
    CHECK(aim_gasscf_ensemble_result_state_info(result, 2, &spectator) == AIM_OK &&
          spectator.selected && spectator.state_id == 17 && spectator.normalized_weight == 0.0 &&
          aim_gasscf_ensemble_result_state_wfn(result, 2));
    const aim_wfn *aggregate = aim_gasscf_ensemble_result_aggregate_wfn(result);
    CHECK(aggregate && aggregate->n_basis_shells == 2 && fabs(midpoint_pair(aggregate) - 1.5*pow(g0, 4)) < 1e-11);
    CHECK(aim_wfn_write_wfx3(aggregate, path) == AIM_OK);
    CHECK(aim_rdm_archive_load(path, &archive) == AIM_OK);
    CHECK(aim_rdm_archive_state_count(archive) == 4 && aim_rdm_archive_record_count(archive) == 2 &&
          aim_rdm_archive_coverage_count(archive) == 2 && aim_rdm_archive_wfx_link_count(archive) == 3);
    aim_rdm_state row;
    CHECK(aim_rdm_archive_state_info(archive, 2, &row) == AIM_OK && !row.selected &&
          row.ensemble_member && row.has_ensemble_weight && row.ensemble_weight == 0.0 &&
          row.state_id == 17 && strstr(row.data_status, "requested_selected=1"));
    aim_rdm_basis_map map;
    CHECK(aim_rdm_archive_basis_map_info(archive, 0, &map) == AIM_OK &&
          fabs(map.coefficients_real[1] - u * pow(2.0 / AIM_PI, 0.75)) < 1e-13);
    CHECK(aim_rdm_archive_basis_map_info(archive, 1, &map) == AIM_OK && map.state_id == -1 &&
          map.active_to_parent && map.active_to_parent[0] == 0 && map.active_to_parent[1] == 1);
    aim_rdm_record r;
    CHECK(aim_rdm_archive_record_info(archive, 1, &r) == AIM_OK && r.trace_verified &&
          r.trace_real == 2.0 && r.rank == 2 && r.bra_state_id == 2 && r.ket_state_id == 2 &&
          strcmp(r.density_kind, "ensemble_average") == 0 && r.source_axis_permutation &&
          r.source_axis_permutation[1] == 2 && r.real_values[0] == 1.5 && r.real_values[5] == 0.25 &&
          r.real_values[3] == 0.0 && r.real_values[6] == -0.25);
    aim_rdm_archive_destroy(archive);
    aim_gasscf_ensemble_result_destroy(result);
    return remove(path) == 0 ? 0 : 1;
fail:
    aim_rdm_archive_destroy(archive);
    aim_gasscf_ensemble_result_destroy(result);
    aim_gasscf_ensemble_spec_destroy(spec);
    aim_wfn_destroy(seed); aim_wfn_destroy(mix); aim_wfn_destroy(bad);
    for (size_t i = 0; i < 3; ++i) aim_wfn_destroy(roots[i]);
    (void)remove(path);
    return 1;
}
