/*
 * test_fci_stark.c — Pure ISO C17 Verification of:
 *   1. H(1s) 4c Dirac-Maxwell & c->inf Pauli ETO (E = -0.5 Ha, Lamb sigma = 17.750 ppm,
 *      Stark S_E = -2.25 vs Bader -T_beta = +6.75 sign inversion)
 *   2. H2+ / D2+ / HD+ ETO Dirac-Maxwell in (E, B) fields: polarizabilities,
 *      Bader -T_beta wrong sign vs L_chem exact closure, CM-frame recoil & isotope
 *      shifts in alpha and Biot-Savart NMR shielding sigma_iso
 *   3. 2-electron H2 (BO) ETO FCI cusp ratio & correlation energy below RHF
 *   4. General polyatomic Slater-determinant FCI (EPR-II, EPR-III, cc-pVDZ):
 *      exact 2-RDM energy closure, FCI state-interaction <Psi_0|Op|Psi_1>, and
 *      Multicomponent NEO-FCI + EPR-III Stark closure on H2+ / D2+ / HD+
 *   --pair-archive: focused correlated H2 / seven-AO He triplet archive and format roundtrips
 *   --eto-jets: clamped one-electron analytic isotope jets without spectral averaging
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

_Static_assert(sizeof(aim_eto_vib_result) == 12u * sizeof(double) &&
               offsetof(aim_eto_vib_result, sigma_B_v0_ppm) == 11u * sizeof(double),
               "Preserve the original caller-allocated isotope comparator ABI");

#define CHECK(cond, msg)                                                                 \
    do {                                                                                 \
        if (!(cond)) {                                                                   \
            fprintf(stderr, "FAIL [%s:%d]: %s\n", __FILE__, __LINE__, (msg));            \
            return 1;                                                                    \
        }                                                                                \
    } while (0)

/* CTest keeps BLAS serial; these independent jobs use a task-count-capped outer OpenMP pool.
 * Without OpenMP, the same loops run serially. */
static int32_t fci_test_outer_workers(int32_t task_count)
{
    int32_t workers = AIM_TEST_THREAD_COUNT;
    return workers < task_count ? workers : task_count;
}

static void run_eto_dm_jobs(const aim_eto_dm_config *configs, int32_t task_count,
                            aim_eto_dm_result *results, int32_t *statuses)
{
    int32_t workers = fci_test_outer_workers(task_count);
    int32_t i;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(workers)
#else
    (void)workers;
#endif
    for (i = 0; i < task_count; ++i) {
        memset(&results[i], 0, sizeof(results[i]));
        aim_ctx *task_ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
        statuses[i] = task_ctx ? aim_run_eto_dirac_maxwell(task_ctx, &configs[i], &results[i]) : AIM_ERR_NOMEM;
        aim_ctx_destroy(task_ctx);
    }
}

static int check_vibrational_isotope_jobs(aim_eto_vib_result *comparator_opt)
{
    static const char *const ions[3] = {"H2+", "D2+", "HD+"};
    static const double masses[3][2] = {
        {AIM_M_PROTON_AU, AIM_M_PROTON_AU},
        {AIM_M_DEUTERON_AU, AIM_M_DEUTERON_AU},
        {AIM_M_PROTON_AU, AIM_M_DEUTERON_AU}
    };
    aim_eto_vib_jets jets[3] = {0};
    int32_t statuses[3];
    int32_t workers = fci_test_outer_workers(3);
    int i;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(workers)
#else
    (void)workers;
#endif
    for (i = 0; i < 3; ++i) {
        aim_ctx *task_ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
        statuses[i] = task_ctx ? aim_eval_eto_vibrational_isotope_jets(
                                     task_ctx, masses[i][0], masses[i][1], AIM_C_AU, 1,
                                     comparator_opt ? &comparator_opt[i] : NULL, &jets[i])
                               : AIM_ERR_NOMEM;
        aim_ctx_destroy(task_ctx);
    }
    for (i = 0; i < 3; ++i) {
        const aim_eto_vib_jets *j = &jets[i];
        if (statuses[i] != AIM_OK) {
            fprintf(stderr, "Clamped %s ETO jet status %d\n", ions[i], (int)statuses[i]);
            return 1;
        }
        printf("Clamped %s ETO R_eq=%.14g E_RR=%.14g E_RRR=%.14g"
               " alpha_par=%.14g alpha_par_stark=%.14g alpha_par_RR=%.14g\n",
               ions[i], j->R_eq_bohr, j->d2E_dR2_ha_bohr2, j->d3E_dR3_ha_bohr3,
               j->alpha_par_bo, j->alpha_par_stark_au, j->d2alpha_par_dR2_au_bohr2);
        CHECK(j->n_xi == 8 && j->n_eta == 5 && j->R_eq_bohr > 1.8 && j->R_eq_bohr < 2.2 &&
              isfinite(j->d2E_dR2_ha_bohr2) && j->d2E_dR2_ha_bohr2 > 0.0 &&
              isfinite(j->d3E_dR3_ha_bohr3) && isfinite(j->d2alpha_par_dR2_au_bohr2),
              "finite-nucleus analytic ETO equilibrium and energy and axial response derivatives");
        CHECK(isfinite(j->alpha_par_bo) && j->alpha_par_bo > 0.0 &&
              isfinite(j->alpha_par_stark_au) &&
              fabs(j->alpha_par_bo - j->alpha_par_stark_au) <= 2e-6 * (1.0 + fabs(j->alpha_par_stark_au)),
              "mixed pencil field curvature agrees with independent fixed-R Stark response");
    }
    return 0;
}

static int check_eto_jet_refusals(void)
{
    aim_eto_vib_result comparator = {.R_eq_bohr = -1.0};
    aim_eto_vib_jets jets = {.R_eq_bohr = -2.0};
    CHECK(aim_eval_eto_vibrational_isotope(NULL, NAN, 0.0, AIM_C_AU, 1, &comparator) == AIM_ERR_ARG,
          "legacy isotope comparator still rejects invalid masses");
    CHECK(aim_eval_eto_vibrational_isotope_jets(NULL, 0.0, 0.0, AIM_C_AU, 1, &comparator, NULL) ==
          AIM_ERR_ARG, "analytic isotope output is mandatory");
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    CHECK(ctx != NULL, "context for mixed ETO dimension refusal");
    int32_t rc = aim_ctx_set_param_i64(ctx, "eto.n_xi", 26);
    if (rc == AIM_OK)
        rc = aim_eval_eto_vibrational_isotope_jets(ctx, 0.0, 0.0, AIM_C_AU, 1, &comparator, &jets);
    aim_ctx_destroy(ctx);
    CHECK(rc == AIM_ERR_UNSUPPORTED && comparator.R_eq_bohr == -1.0 && jets.R_eq_bohr == -2.0,
          "130 spatial functions refuse before evaluation and leave both outputs untouched");
    return 0;
}

static void run_h2p_series_jobs(aim_h2p_series_report results[2], int32_t statuses[2])
{
    int32_t workers = fci_test_outer_workers(2);
    int is_hd;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(workers)
#else
    (void)workers;
#endif
    for (is_hd = 0; is_hd <= 1; ++is_hd) {
        memset(&results[is_hd], 0, sizeof(results[is_hd]));
        aim_ctx *task_ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
        statuses[is_hd] = task_ctx ? aim_eval_h2p_hd_series(
                                         task_ctx, is_hd, 2.0, "cc-pvdz", "prot-sp-iso", &results[is_hd])
                                   : AIM_ERR_NOMEM;
        aim_ctx_destroy(task_ctx);
    }
}

static int check_native_fci_pair_archive(const aim_wfn *source, int32_t n_electrons,
                                         int32_t expected_multiplicity, double expected_ms,
                                         double expected_energy, int correlated,
                                         const char *file_stem)
{
    aim_rdm_archive *archive = NULL, *roundtrip_archive = NULL;
    aim_rdm_archive *h5_archive = NULL;
    aim_wfn *roundtrip = NULL, *h5_roundtrip = NULL;
    char path[512] = {0}, h5_path[512] = {0}, h5_wfx_path[512] = {0}, reason[128] = {0};
    aim_rdm_state state;
    aim_rdm_record one, pair, original_pair;
    size_t n = 0u;
    double purity = 0.0;
    const char *stage = "path setup";
    int32_t status = AIM_OK;
    int ok = 0;
    int path_len = file_stem ? snprintf(path, sizeof(path), "%s/%s.wfx", AIM_BINARY_DIR, file_stem) : -1;
    if (!source || !file_stem || !isfinite(expected_energy) || path_len < 0 ||
        (size_t)path_len >= sizeof(path)) goto done;
    stage = "source archive availability and counts";
    if (aim_wfn_pair_density_unavailable(source, reason, sizeof(reason)) != 0 ||
        aim_wfn_rdm_archive_copy(source, &archive) != AIM_OK || !archive ||
        aim_rdm_archive_state_count(archive) != 1u || aim_rdm_archive_record_count(archive) != 2u ||
        aim_rdm_archive_basis_root_count(archive) != 1u || aim_rdm_archive_basis_map_count(archive) != 1u ||
        aim_rdm_archive_coverage_count(archive) != 2u || aim_rdm_archive_wfx_link_count(archive) != 1u) goto done;
    stage = "source state, spin and record metadata";
    if (aim_rdm_archive_state_info(archive, 0u, &state) != AIM_OK || state.state_id != 0 || !state.selected ||
        !state.solved || !state.converged || !state.has_energy || !state.has_spin_projection ||
        !state.has_native_root || !state.root_resolved || state.native_root != 0 || state.root_index_base != 0 ||
        !state.method || strcmp(state.method, "native_real_FCI") != 0 ||
        fabs(state.spin_projection - expected_ms) > 1e-12 ||
        fabs(state.energy - expected_energy) > 1e-12 ||
        (expected_multiplicity > 0 && (!state.has_multiplicity || state.multiplicity != expected_multiplicity)) ||
        (expected_multiplicity == 0 && state.has_multiplicity) ||
        aim_rdm_archive_record_info(archive, 0u, &one) != AIM_OK ||
        aim_rdm_archive_record_info(archive, 1u, &pair) != AIM_OK || one.rank != 1u || pair.rank != 2u ||
        one.n_axes != 2u || pair.n_axes != 4u || one.value_count == 0u ||
        pair.value_count != one.value_count * one.value_count || !one.has_trace || !pair.has_trace ||
        !one.trace_verified || !pair.trace_verified || fabs(one.trace_real - n_electrons) > 1e-8 ||
        fabs(pair.trace_real - (double)n_electrons * (double)(n_electrons - 1)) > 1e-8 ||
        !pair.source_index_convention || strcmp(pair.source_index_convention,
                                                "chemist_spin_summed_spatial_pqrs.v1") != 0 ||
        !pair.source_axis_permutation || pair.source_axis_permutation[0] != 0u ||
        pair.source_axis_permutation[1] != 2u || pair.source_axis_permutation[2] != 1u ||
        pair.source_axis_permutation[3] != 3u || !pair.label || !strstr(pair.label, "E1=") ||
        !strstr(pair.label, "E2=") || !strstr(pair.label, "Ecore=") ||
        !strstr(pair.label, "Econtract-EFCI") || !strstr(pair.label, "contraction sum_r")) goto done;
    stage = "source tensor dimensions";
    n = (size_t)one.dimensions[0];
    if (one.dimensions[1] != (uint64_t)n || pair.dimensions[0] != (uint64_t)n ||
        pair.dimensions[1] != (uint64_t)n || pair.dimensions[2] != (uint64_t)n ||
        pair.dimensions[3] != (uint64_t)n) goto done;
    stage = "source tensor contraction";
    for (size_t p = 0u; p < n; ++p) {
        for (size_t q = 0u; q < n; ++q) {
            purity += one.real_values[p * n + q] * one.real_values[q * n + p];
            double contraction = 0.0;
            for (size_t r = 0u; r < n; ++r)
                contraction += pair.real_values[((p * n + r) * n + q) * n + r];
            double expected = (double)(n_electrons - 1) * one.real_values[p * n + q];
            if (fabs(contraction - expected) > 1e-8 * fmax(1.0, fabs(expected))) goto done;
        }
    }
    stage = "correlated one-RDM witness";
    if (correlated && !(purity < (double)n_electrons * (double)n_electrons - 1e-8)) goto done;
    stage = "WFX export";
    if (aim_wfn_write_wfx3(source, path) != AIM_OK) goto done;
    stage = "WFX parse/load";
    roundtrip = aim_wfn_load_wfx(path, &status);
    if (!roundtrip || status != AIM_OK) goto done;
    stage = "WFX exact pair rehydration";
    if (aim_wfn_pair_density_unavailable(roundtrip, reason, sizeof(reason)) != 0) goto done;
    stage = "WFX archive state/record identity";
    if (aim_wfn_rdm_archive_copy(roundtrip, &roundtrip_archive) != AIM_OK || !roundtrip_archive ||
        aim_rdm_archive_state_count(roundtrip_archive) != 1u || aim_rdm_archive_record_count(roundtrip_archive) != 2u ||
        aim_rdm_archive_state_info(roundtrip_archive, 0u, &state) != AIM_OK || state.state_id != 0 ||
        !state.selected || !state.has_native_root || !state.root_resolved || state.native_root != 0 ||
        aim_rdm_archive_record_info(roundtrip_archive, 1u, &pair) != AIM_OK || pair.rank != 2u ||
        pair.value_count == 0u) goto done;
    stage = "WFX pair archive value comparison";
    if (aim_rdm_archive_record_info(archive, 1u, &original_pair) != AIM_OK ||
        original_pair.value_count != pair.value_count) goto done;
    for (size_t i = 0u; i < pair.value_count; ++i)
        if (fabs(pair.real_values[i] - original_pair.real_values[i]) > 1e-15) goto done;
    if (aim_has_hdf5()) {
        stage = "HDF5 conversion";
        int h5_len = snprintf(h5_path, sizeof(h5_path), "%s/%s.aimh5", AIM_BINARY_DIR, file_stem);
        int h5_wfx_len = snprintf(h5_wfx_path, sizeof(h5_wfx_path), "%s/%s_h5_roundtrip.wfx",
                                  AIM_BINARY_DIR, file_stem);
        if (h5_len < 0 || (size_t)h5_len >= sizeof(h5_path) ||
            h5_wfx_len < 0 || (size_t)h5_wfx_len >= sizeof(h5_wfx_path) ||
            aim_wfx_to_h5(path, h5_path) != AIM_OK || aim_h5_to_wfx(h5_path, h5_wfx_path) != AIM_OK) goto done;
        stage = "HDF5 roundtrip WFX parse/load";
        h5_roundtrip = aim_wfn_load_wfx(h5_wfx_path, &status);
        if (!h5_roundtrip || status != AIM_OK) goto done;
        stage = "HDF5 roundtrip exact pair rehydration";
        if (aim_wfn_pair_density_unavailable(h5_roundtrip, reason, sizeof(reason)) != 0) goto done;
        stage = "HDF5 roundtrip archive state/record identity";
        if (aim_wfn_rdm_archive_copy(h5_roundtrip, &h5_archive) != AIM_OK || !h5_archive ||
            aim_rdm_archive_state_count(h5_archive) != 1u || aim_rdm_archive_record_count(h5_archive) != 2u ||
            aim_rdm_archive_state_info(h5_archive, 0u, &state) != AIM_OK || state.state_id != 0 ||
            !state.selected || !state.has_native_root || !state.root_resolved || state.native_root != 0 ||
            aim_rdm_archive_record_info(h5_archive, 1u, &pair) != AIM_OK || pair.rank != 2u ||
            pair.value_count != original_pair.value_count) goto done;
        stage = "HDF5 pair archive value comparison";
        for (size_t i = 0u; i < pair.value_count; ++i)
            if (fabs(pair.real_values[i] - original_pair.real_values[i]) > 1e-15) goto done;
    }
    ok = 1;
done:
    if (!ok) fprintf(stderr, "FAIL [%s:%d]: exact native FCI pair archive (%s), stage: %s, status: %d%s%s\n",
                     __FILE__, __LINE__, file_stem ? file_stem : "null", stage, (int)status,
                     reason[0] ? ", pair reason: " : "", reason);
    if (path[0]) remove(path);
    if (h5_wfx_path[0]) remove(h5_wfx_path);
    if (h5_path[0]) remove(h5_path);
    aim_wfn_destroy(roundtrip);
    aim_wfn_destroy(h5_roundtrip);
    aim_rdm_archive_destroy(h5_archive);
    aim_rdm_archive_destroy(roundtrip_archive);
    aim_rdm_archive_destroy(archive);
    return ok ? 0 : 1;
}

static int check_native_fci_pair_regressions(aim_ctx *ctx, const aim_fci_result *existing_h2,
                                             const char *h2_file_stem, const char *he_file_stem)
{
    const double Z_h2[2] = {1.0, 1.0};
    const double xyz_h2[6] = {0.0, 0.0, -0.7, 0.0, 0.0, 0.7};
    const double Z_he[1] = {2.0}, xyz_he[3] = {0.0, 0.0, 0.0};
    const int32_t shell_atom[5] = {0, 0, 0, 0, 0};
    const int32_t shell_l[5] = {0, 0, 0, 0, 1};
    const int32_t shell_nprim[5] = {1, 1, 1, 1, 1};
    const double exponents[5] = {8.0, 2.2, 0.65, 0.18, 1.1};
    const double coefficients[5] = {1.0, 1.0, 1.0, 1.0, 1.0};
    const double seed_occ[1] = {1.0};
    const double seed_mo[7] = {1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    aim_fci_config he_cfg;
    aim_fci_result h2_owned = {0}, he = {0};
    aim_wfn *he_basis = NULL;
    const aim_fci_result *h2 = existing_h2;
    int failed = 0;
    if (!ctx || !h2_file_stem || !he_file_stem) return 1;
    if (!h2) {
        aim_fci_config h2_cfg;
        aim_fci_config_default(&h2_cfg);
        h2_cfg.basis_name = "cc-pvdz";
        h2_cfg.n_roots = 1;
        if (aim_run_fci(ctx, 2, Z_h2, NULL, xyz_h2, &h2_cfg, &h2_owned) != AIM_OK) {
            fprintf(stderr, "FAIL: H2 cc-pVDZ FCI for native pair archive\n");
            failed = 1;
            goto done;
        }
        h2 = &h2_owned;
    }
    if (!h2->root_wfn || !h2->root_wfn[0] || !h2->energies_ha ||
        !(fabs(h2->two_rdm_energy_err_ha) < 1e-11) ||
        check_native_fci_pair_archive(h2->root_wfn[0], 2, 0, 0.0, h2->energies_ha[0], 1,
                                      h2_file_stem) != 0) {
        fprintf(stderr, "FAIL: correlated H2 native FCI pair archive\n");
        failed = 1;
        goto done;
    }
    he_basis = aim_wfn_create_gto(1, Z_he, xyz_he, 5, shell_atom, shell_l, shell_nprim,
                                  exponents, coefficients, 0, 0, 1, seed_occ, seed_mo);
    if (!he_basis) {
        fprintf(stderr, "FAIL: He triplet seven-AO FCI basis setup\n");
        failed = 1;
        goto done;
    }
    aim_fci_config_default(&he_cfg);
    he_cfg.template_basis_wfn = he_basis;
    he_cfg.multiplicity = 3;
    he_cfg.n_roots = 1;
    if (aim_run_fci(ctx, 1, Z_he, NULL, xyz_he, &he_cfg, &he) != AIM_OK ||
        he.n_mo != 7 || he.n_alpha != 2 || he.n_beta != 0 || he.n_det != 21 ||
        !he.root_wfn || !he.root_wfn[0] || !he.energies_ha ||
        !(fabs(he.two_rdm_energy_err_ha) < 1e-11) ||
        check_native_fci_pair_archive(he.root_wfn[0], 2, 3, 1.0, he.energies_ha[0], 0,
                                      he_file_stem) != 0) {
        fprintf(stderr, "FAIL: He triplet seven-AO native FCI pair archive\n");
        failed = 1;
    }
done:
    aim_fci_result_free(&he);
    aim_wfn_destroy(he_basis);
    aim_fci_result_free(&h2_owned);
    return failed;
}

static int require_joint_pauli_shielding(void)
{
    int failed = 0;
    aim_h2p_series_report reports[2];
    int32_t statuses[2];
    run_h2p_series_jobs(reports, statuses);
    for (int hd = 0; hd <= 1; ++hd) {
        const char *ion = hd ? "HD+" : "H2+";
        int32_t rc = statuses[hd];
        if (rc != AIM_OK) {
            fprintf(stderr, "%s joint Pauli shielding: series failed (%d)\n", ion, (int)rc);
            failed = 1;
            continue;
        }
        const aim_h2p_series_report *rep = &reports[hd];
        const double a = rep->sigma_pauli_ppm[0], b = rep->sigma_pauli_ppm[1];
        const double ref_a = hd ? 11.31454756 : 11.302970325;
        const double ref_b = hd ? 11.33019821 : 11.302970325;
        const double ref_energy = hd ? -0.597897968608955 : -0.597139063079175;
        printf("%s joint Pauli shielding (ppm): A=%.10f B=%.10f B-A=%.10f\n", ion, a, b, b - a);
        /* These are the separately reported leading-order Pauli results.
         * The finite-c relativistic DVR rungs intentionally leave their
         * NMR operators unavailable until that response is implemented. */
        if (!isfinite(a) || !isfinite(b) ||
            rep->sigma_pauli_modes_radial <= 0 || rep->sigma_pauli_nxi <= 0 || rep->sigma_pauli_neta <= 0 ||
            fabs(rep->sigma_pauli_ground_energy_ha - ref_energy) > 1e-9 ||
            fabs(a - ref_a) > 1e-5 || fabs(b - ref_b) > 1e-5 ||
            !isnan(rep->rungs[AIM_H2P_RUNG_AIM_QUANTUM_REL].nmr_sigma_A_ppm) ||
            !isnan(rep->rungs[AIM_H2P_RUNG_AIM_QUANTUM_REL].nmr_sigma_B_ppm) ||
            (hd ? b - a < 1e-4 : fabs(b - a) > 1e-6)) {
            fprintf(stderr, "%s joint Pauli shielding reference/isotope qualification failed\n", ion);
            failed = 1;
        }
    }
    return failed;
}

int main(int argc, char **argv)
{
    CHECK(aim_test_serial_openblas(), "serial OpenBLAS test budget");
    if (argc == 2 && strcmp(argv[1], "--eto-jets") == 0) {
        if (check_eto_jet_refusals() != 0) return 1;
        return check_vibrational_isotope_jobs(NULL);
    }
    if (argc == 2 && strcmp(argv[1], "--pair-archive") == 0) {
        aim_ctx *pair_ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
        if (!pair_ctx) {
            fprintf(stderr, "FAIL: aim_ctx_create for native pair archive regressions\n");
            return 1;
        }
        int pair_status = check_native_fci_pair_regressions(
            pair_ctx, NULL, "fci_pair_archive_quick_h2", "fci_pair_archive_quick_he_triplet");
        aim_ctx_destroy(pair_ctx);
        if (pair_status != 0) return pair_status;
        printf("PASS: native FCI H2/He pair archive and WFX/HDF5 roundtrips.\n");
        return 0;
    }
    if (argc == 2 && strcmp(argv[1], "--require-joint-shielding") == 0)
        return require_joint_pauli_shielding();

    CHECK(argc == 1, "unexpected argument");

    aim_ctx *ctx = NULL;

    /* 1. Hydrogen atom ETO benchmark: Pauli limit vs 4c Dirac-Maxwell */
    {
        aim_eto_dm_config cfg;
        aim_eto_dm_config_default(&cfg);
        cfg.R_bohr = 2.0;
        cfg.Z_A = 1.0;
        cfg.Z_B = 0.0;
        cfg.c_au = 1e9; /* Pauli c -> inf */
        cfg.finite_nucleus = 0;
        cfg.m_max = 1;
        cfg.n_xi = 10;
        cfg.n_eta = 7;

        aim_eto_dm_config jobs[6];
        aim_eto_dm_result results[6];
        int32_t statuses[6];
        jobs[0] = cfg;
        cfg.e_field_au[2] = 0.005;
        jobs[1] = cfg;
        cfg.e_field_au[2] = -0.005;
        jobs[2] = cfg;
        cfg.gauge_origin_bohr[2] = 10.0;
        jobs[3] = cfg;
        cfg.gauge_origin_bohr[2] = 0.0;
        cfg.e_field_au[2] = 0.0;
        cfg.c_au = AIM_C_AU;
        cfg.finite_nucleus = 0;
        jobs[4] = cfg;
        cfg.finite_nucleus = 1;
        jobs[5] = cfg;

        /* The six independent H(1s) configurations own the configured AIM worker budget. */
        run_eto_dm_jobs(jobs, 6, results, statuses);
        aim_eto_dm_result r_nr0 = results[0], r_nrF = results[1], r_nrMinusF = results[2];
        aim_eto_dm_result moved = results[3], point = results[4], r_4c = results[5];
        CHECK(statuses[0] == AIM_OK, "H atom NR ETO");
        CHECK(fabs(r_nr0.E_total_ha - (-0.5)) < 1e-6, "H(1s) NR energy == -0.5 Ha");
        CHECK(fabs(r_nr0.T_beta_ha - 0.5) < 1e-5, "H(1s) NR virial T == +0.5 Ha");
        CHECK(fabs(r_nr0.cusp_slope_ratio_A - 1.0) < 0.05, "H(1s) ETO Kato cusp ratio ~ 1.0");
        printf("H(1s) NR ETO: E=%.9f T=%.7f sigma=%.5f ppm cusp=%.4f\n",
               r_nr0.E_total_ha, r_nr0.T_beta_ha, r_nr0.sigma_iso_A_ppm, r_nr0.cusp_slope_ratio_A);
        CHECK(fabs(r_nr0.sigma_iso_A_ppm - 17.75045) < 0.25, "H(1s) Lamb NMR shielding ~ 17.75 ppm");

        CHECK(statuses[1] == AIM_OK, "H atom NR Stark F=0.005");
        CHECK(statuses[2] == AIM_OK, "H atom NR Stark F=-0.005");
        CHECK(statuses[3] == AIM_OK &&
              fabs(moved.E_total_ha - r_nrMinusF.E_total_ha) < 1e-10,
              "neutral hydrogen field energy is invariant under an origin displacement");
        /* The even coefficient is independent of the ion/dipole origin. */
        double S_E = (0.5 * (r_nrF.E_total_ha + r_nrMinusF.E_total_ha) - r_nr0.E_total_ha) / (0.005 * 0.005);
        double S_B = -(0.5 * (r_nrF.T_beta_ha + r_nrMinusF.T_beta_ha) - r_nr0.T_beta_ha) / (0.005 * 0.005);
        printf("H(1s) Stark witness: S_E=%.6f (exact -2.25) | Bader -T S_B=%.6f (virial +6.75)\n", S_E, S_B);
        CHECK(fabs(S_E - (-2.25)) < 0.03, "H(1s) Stark S_E == -2.25");
        CHECK(fabs(S_B - 6.75) < 0.15 && S_B > 0.0, "H(1s) Bader -T S_B == +6.75 wrong sign");

        CHECK(statuses[4] == AIM_OK, "H atom point-nucleus Dirac");
        /* Rationalized c^2 (sqrt(1 - 1/c^2) - 1), with rest energy removed. */
        const double e_point = -1.0 / (1.0 + sqrt(1.0 - 1.0 / (jobs[4].c_au * jobs[4].c_au)));
        CHECK(fabs(point.E_total_ha - e_point) < 1e-6, "point Dirac H(1s) analytical energy");
        /* Compare finite-c and Pauli energies with the same point nucleus,
         * basis, geometry, and masses. The two independently checked energy
         * errors are each below 1e-6 Ha, so their difference is bounded by
         * 2e-6 Ha by the triangle inequality. */
        const double point_rel_shift_exact = e_point + 0.5;
        const double point_rel_shift = point.E_total_ha - r_nr0.E_total_ha;
        CHECK(fabs(point_rel_shift - point_rel_shift_exact) < 2e-6,
              "matched point-nucleus ETO finite-c to Pauli energy shift");

        CHECK(statuses[5] == AIM_OK, "H atom 4c Dirac-Maxwell");
        double finite_size_shift = r_4c.E_total_ha - point.E_total_ha;
        printf("H(1s) 4c finite-nucleus E=%.9f | point finite-c shift=%.4e Ha | finite-size shift=%.4e Ha | sigma=%.5f ppm\n",
               r_4c.E_total_ha, point_rel_shift, finite_size_shift, r_4c.sigma_iso_A_ppm);
    }

    /* 2. H2+ at R=2.0: 4c Dirac-Maxwell ETO & Vibrational Isotope Shifts H2+ vs D2+ vs HD+ */
    {
        aim_eto_dm_config cfg;
        aim_eto_dm_config_default(&cfg);
        cfg.R_bohr = 2.0;
        cfg.Z_A = 1.0;
        cfg.Z_B = 1.0;
        cfg.c_au = AIM_C_AU;
        cfg.finite_nucleus = 1;
        cfg.m_max = 1;
        cfg.n_xi = 9;
        cfg.n_eta = 6;

        aim_eto_dm_config jobs[9];
        aim_eto_dm_result results[9];
        int32_t statuses[9];
        jobs[0] = cfg;
        cfg.e_field_au[2] = 0.002;
        jobs[1] = cfg;
        cfg.e_field_au[2] = 0.0;
        cfg.e_field_au[0] = 0.002;
        jobs[2] = cfg;
        cfg.c_au = 1e9;
        cfg.finite_nucleus = 0;
        cfg.e_field_au[0] = 0.0;
        cfg.R_bohr = 0.7985;
        cfg.m_max = 0;
        jobs[3] = cfg;
        cfg.m_max = 1;
        jobs[4] = cfg;
        cfg.R_bohr = 2.0;
        cfg.m_max = 0;
        jobs[5] = cfg;
        cfg.e_field_au[2] = 0.002;
        jobs[6] = cfg;
        cfg.e_field_au[2] = -0.002;
        jobs[7] = cfg;
        cfg.gauge_origin_bohr[2] = 10.0;
        jobs[8] = cfg;

        /* The nine independent H2+ configurations share one task-count-capped outer pool. */
        run_eto_dm_jobs(jobs, 9, results, statuses);
        aim_eto_dm_result r0 = results[0], rfz = results[1], rfx = results[2];
        aim_eto_dm_result short0 = results[3], short1 = results[4];
        aim_eto_dm_result axis0 = results[5], axisP = results[6], axisM = results[7], shifted_ion = results[8];
        CHECK(statuses[0] == AIM_OK, "H2+ 4c ETO F=0");
        CHECK(statuses[1] == AIM_OK, "H2+ 4c ETO Fz");
        CHECK(statuses[2] == AIM_OK, "H2+ 4c ETO Fx");

        double SE_par = (rfz.E_total_ha - r0.E_total_ha) / (0.002 * 0.002);
        double SB_par = -(rfz.T_beta_ha - r0.T_beta_ha) / (0.002 * 0.002);
        double SE_perp = (rfx.E_total_ha - r0.E_total_ha) / (0.002 * 0.002);
        double SB_perp = -(rfx.T_beta_ha - r0.T_beta_ha) / (0.002 * 0.002);
        double a_par = -2.0 * SE_par, a_perp = -2.0 * SE_perp;
        printf("H2+ 4c Dirac-Maxwell: E0=%.9f alpha_par=%.6f alpha_perp=%.6f | S_B_par=%.5f S_B_perp=%.5f | sigma=%.4f ppm | L_chem_err=%.2e\n",
               r0.E_total_ha, a_par, a_perp, SB_par, SB_perp, r0.sigma_iso_A_ppm, r0.E_aim_closure_err);
        CHECK(fabs(r0.E_elec_ha - (-1.10264)) < 5e-4 && fabs(r0.E_total_ha - (-0.60264)) < 5e-4,
              "H2+ 4c Dirac ETO electronic (-1.10264 Ha) and total (-0.60264 Ha) energy");
        /* Fixed-nucleus NR tensor at R=2, Table 6 in arXiv:0812.4595. */
        CHECK(fabs(a_par - 5.07765) < 0.05 && fabs(a_perp - 1.75765) < 0.05, "H2+ 4c alpha_par ~ 5.078, alpha_perp ~ 1.758");
        CHECK(SE_par < -2.4 && SB_par > 0.25 && SE_perp < -0.8 && SB_perp > 1.3,
              "H2+ Bader -T_beta has wrong sign in BOTH axial and transverse Stark orientations");
        CHECK(r0.E_aim_closure_err >= 0.0 && r0.E_aim_closure_err < 1e-10, "H2+ 4c L_chem exact energy closure");

        /* On the axially symmetric ground state the |m|=1 sectors decouple.
         * At short R, splitting T equally between the two unit charges
         * gives H_e >= -2 Ha by the one-center Coulomb ground-state bound. */
        CHECK(statuses[3] == AIM_OK, "short-R axial ground state");
        CHECK(statuses[4] == AIM_OK, "short-R full angular basis");
        /* Independent Laguerre/Legendre Rayleigh-Ritz reference, converged
         * from (20,10) through (28,12) polynomials at two radial scales. */
        CHECK(short0.E_total_ha >= 1.0 / jobs[3].R_bohr - 2.0 &&
              fabs(short0.E_total_ha + 0.302955819510) < 1e-6 &&
              fabs(short0.E_total_ha - short1.E_total_ha) < 1e-7,
              "short-R clamped energy, Coulomb lower bound and magnetic-sector parity");

        CHECK(statuses[5] == AIM_OK, "R=2 axial zero field");
        CHECK(statuses[6] == AIM_OK, "R=2 positive axial field");
        CHECK(statuses[7] == AIM_OK, "R=2 negative axial field");
        double axial_c2 = ((axisP.E_total_ha - axis0.E_total_ha) +
                           (axisM.E_total_ha - axis0.E_total_ha)) / (2.0 * 0.002 * 0.002);
        CHECK(fabs(axial_c2 + 0.5 * 5.07765) < 0.025 &&
              fabs(axisP.E_total_ha - axisM.E_total_ha) < 1e-9 &&
              axisP.N_A > 0.5 && fabs(axisP.N_A - axisM.N_B) < 1e-6,
              "axial Stark curvature and raw basin populations under field reversal");
        CHECK(statuses[8] == AIM_OK &&
              fabs((shifted_ion.E_total_ha - axisM.E_total_ha) + 0.02) < 1e-10,
              "cation field energy changes by Q times F dot displacement of the origin");

        aim_eto_vib_result vibrational[3];
        CHECK(check_vibrational_isotope_jobs(vibrational) == 0, "isotope jets and separate comparator");
        aim_eto_vib_result v_h2p = vibrational[0];
        aim_eto_vib_result v_d2p = vibrational[1];
        aim_eto_vib_result v_hdp = vibrational[2];
        printf("Seven-node Chebyshev comparator H2+(v=0 E=%.7f a_par=%.4f sig=%.4f) | D2+(E=%.7f a_par=%.4f sig=%.4f) | HD+(E=%.7f a_par=%.4f sigH=%.4f sigD=%.4f)\n",
               v_h2p.E_v0_ha, v_h2p.alpha_par_v0, v_h2p.sigma_A_v0_ppm,
               v_d2p.E_v0_ha, v_d2p.alpha_par_v0, v_d2p.sigma_A_v0_ppm,
               v_hdp.E_v0_ha, v_hdp.alpha_par_v0, v_hdp.sigma_A_v0_ppm, v_hdp.sigma_B_v0_ppm);
        CHECK(v_d2p.E_v0_ha < v_hdp.E_v0_ha && v_hdp.E_v0_ha < v_h2p.E_v0_ha, "Isotope ZPE ordering E(D2+) < E(HD+) < E(H2+)");
        CHECK(v_d2p.alpha_par_v0 < v_h2p.alpha_par_v0, "Isotope polarizability shift alpha(D2+) < alpha(H2+)");
    }

    ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "aim_ctx_create");

    /* 3. Two-electron ETO FCI on H2 (R=1.4 bohr) */
    {
        double E_h2 = 0.0, cusp = 0.0;
        CHECK(aim_run_eto_2e_fci(ctx, 1.4, 1.0, 1.0, 0.0, 4, 3, &E_h2, &cusp) == AIM_OK, "H2 2e ETO FCI");
        printf("H2 (R=1.4) 2e ETO FCI: E0=%.7f Ha | cusp_ratio=%.4f\n", E_h2, cusp);
        CHECK(E_h2 < -1.160 && E_h2 > -1.176, "H2 2e ETO FCI recovers correlation well below RHF (-1.133 Ha)");
        CHECK(cusp > 0.85 && cusp < 1.15, "H2 2e ETO Kato cusp ratio ~ 1.0");

        /* In the united-focus limit a single orbital is exp(-zeta*r).
         * For helium its doubly occupied energy is zeta^2 - 4*zeta + 5*zeta/8. */
        const double zeta = 1.45;
        double E_he, E_fwd, E_rev;
        CHECK(aim_run_eto_2e_fci(ctx, 1e-6, 2.0, 0.0, 0.0, 1, 1, &E_he, NULL) == AIM_OK,
              "helium one-orbital singlet");
        CHECK(fabs(E_he - (zeta*zeta - 4.0*zeta + 5.0*zeta/8.0)) < 1e-8,
              "helium singlet one-electron and Coulomb pair normalization");
        CHECK(aim_run_eto_2e_fci(ctx, 1.4, 2.0, 1.0, 0.001, 3, 3, &E_fwd, NULL) == AIM_OK &&
              aim_run_eto_2e_fci(ctx, 1.4, 1.0, 2.0, -0.001, 3, 3, &E_rev, NULL) == AIM_OK,
              "reversed heteronuclear molecule in reversed field");
        CHECK(fabs(E_fwd - E_rev) < 1e-10, "singlet total energy under inversion");
        /* The one-orbital state is even about the midpoint. Only the fixed
         * nuclear dipole contributes to its linear Stark shift. */
        CHECK(aim_run_eto_2e_fci(ctx, 1.4, 2.0, 1.0, 0.001, 1, 1, &E_fwd, NULL) == AIM_OK &&
              aim_run_eto_2e_fci(ctx, 1.4, 2.0, 1.0, -0.001, 1, 1, &E_rev, NULL) == AIM_OK,
              "one-orbital heteronuclear Stark pair");
        CHECK(fabs((E_fwd - E_rev)/0.002 - 0.7) < 1e-10, "nuclear dipole sign and field units");
    }

    /* 4. General GTO Slater-determinant FCI on H2 & LiH (EPR-III / cc-pVDZ) + State Interaction */
    {
        const double Z_h2[2] = {1.0, 1.0};
        const double xyz_h2[6] = {0.0, 0.0, -0.7, 0.0, 0.0, 0.7};
        aim_fci_config cfg;
        aim_fci_config_default(&cfg);
        cfg.basis_name = "cc-pvdz";
        cfg.n_roots = 3;
        aim_fci_result res = {0};
        CHECK(aim_run_fci(ctx, 2, Z_h2, NULL, xyz_h2, &cfg, &res) == AIM_OK, "H2 cc-pVDZ FCI");
        printf("H2 GTO cc-pVDZ FCI: ndet=%d E0=%.8f Ha E1=%.8f Ha | 2-RDM_err=%.2e | alpha_zz_sos=%.5f | mu01_z=%.5f\n",
               (int)res.n_det, res.energies_ha[0], res.energies_ha[1], res.two_rdm_energy_err_ha,
               res.alpha_sos_au[8], res.transition_dipole_01_au[2]);
        CHECK(res.energies_ha[0] < -1.145, "H2 cc-pVDZ FCI below RHF");
        CHECK(fabs(res.two_rdm_energy_err_ha) < 1e-11, "H2 exact 2-RDM energy reconstruction");
        CHECK(res.root_wfn[0] != NULL && res.root_wfn[1] != NULL, "FCI root wavefunctions built");
        CHECK(check_native_fci_pair_regressions(ctx, &res, "fci_pair_archive_h2_correlated",
                                                "fci_pair_archive_he_triplet") == 0,
              "correlated H2 and maximum-Ms He triplet pair archives and WFX/HDF5 roundtrips");

        aim_state_interaction_atom si_at[2];
        aim_state_interaction_report si_rep;
        CHECK(res.transition_rdm_01_ao != NULL, "FCI roots supply their transition density matrix");
        CHECK(aim_eval_state_interaction(ctx, res.root_wfn[0], res.root_wfn[1], res.transition_rdm_01_ao,
                                         res.energies_ha[1] - res.energies_ha[0],
                                         si_at, &si_rep) == AIM_OK,
              "FCI root0-root1 state interaction");
        for (int axis = 0; axis < 3; ++axis) {
            CHECK(fabs(si_rep.mu_length_exact[axis] - res.transition_dipole_01_au[axis]) < 1e-10,
                  "AO contraction reproduces the CI transition dipole");
        }
        CHECK(fabs(si_rep.overlap_01) < 1e-10, "orthogonal FCI root transition density trace");
        CHECK(fabs(si_rep.closure_error_mu) < 1e-10, "FCI transition dipole closes over the raw basin integrals");
        aim_fci_result_free(&res);

        /* The first neutral transition can be spin-forbidden. For the ion,
         * direct one-electron diagonalization in cc-pVDZ (PySCF/libcint)
         * gives a bright axial transition, independent of eigenvector phase. */
        const double xyz_ion[6] = {0, 0, -1, 0, 0, 1};
        cfg.net_charge = 1;
        cfg.multiplicity = 2;
        CHECK(aim_run_fci(ctx, 2, Z_h2, NULL, xyz_ion, &cfg, &res) == AIM_OK &&
              res.transition_rdm_01_ao != NULL, "one-electron ion supplies its bright transition density");
        CHECK(aim_eval_state_interaction(ctx, res.root_wfn[0], res.root_wfn[1], res.transition_rdm_01_ao,
                                         res.energies_ha[1] - res.energies_ha[0],
                                         si_at, &si_rep) == AIM_OK, "H2+ resolved g-to-u transition");
        CHECK(fabs(fabs(si_rep.mu_length_exact[2]) - 1.08520503) < 1e-6 &&
              fabs(si_rep.mu_length_exact[2] - res.transition_dipole_01_au[2]) < 1e-10 &&
              si_rep.closure_error_mu < 1e-5 && fabs(si_rep.overlap_01) < 1e-10,
              "bright axial transition agrees with independent AO integrals and regional quadrature");
        aim_fci_result_free(&res);
    }

    /* 5. EPR-III & Multicomponent NEO-FCI Stark closure on H2+, D2+, HD+ */
    {
        const double Z_ion[2] = {1.0, 1.0};
        const double m_h2p[2] = {AIM_M_PROTON_AU, AIM_M_PROTON_AU};
        const double m_d2p[2] = {AIM_M_DEUTERON_AU, AIM_M_DEUTERON_AU};
        const double m_hdp[2] = {AIM_M_PROTON_AU, AIM_M_DEUTERON_AU};
        const double xyz_ion[6] = {0.0, 0.0, -1.0, 0.0, 0.0, 1.0};

        aim_stark_closure_report st_epriii, st_neo_h2p, st_neo_hdp;
        CHECK(aim_eval_stark_closure(ctx, 2, Z_ion, m_h2p, xyz_ion, "epr-iii", 1, 0, &st_epriii) == AIM_OK,
              "H2+ EPR-III Stark closure");
        printf("H2+ EPR-III GTO FCI: E0=%.7f alpha_par=%.4f (SOS=%.4f) | Bader -T=%.4f vs exact=%.4f | CT_closure=%.2e | cusp=%.4f\n",
               st_epriii.E0_ha, st_epriii.alpha_par_ff, st_epriii.alpha_par_sos,
               st_epriii.c2_par_bader_negT, st_epriii.c2_par_exact,
               st_epriii.alpha_par_closure_err, st_epriii.cusp_slope_ratio);
        CHECK(fabs(st_epriii.alpha_par_ff - st_epriii.alpha_par_sos) < 1e-2, "EPR-III alpha_ff == alpha_sos");
        CHECK(fabs(st_epriii.alpha_par_closure_err) < 1e-4, "EPR-III Keith CT+pol closure");
        /* The EPR-III orbital of H2+ changes sign in its diffuse tail, u = 2.43 on the mid-plane: rho and its gradient
         * vanish on that zero surface and the ratios that follow the zero-flux surface are 0/0 in the density form.
         * The orbital form is regular through it; the surface ends there, and the 1.2e-5 electrons beyond are regions
         * of their own that belong to neither atom (CONVENTIONS.md, K3 and Principle 5), carrying part of the dipole
         * response, so the closure holds only with them counted, and then to the quadrature tolerance. */
        printf("H2+ EPR-III regions beyond the zero surface: N_outer=%.6e dN/dF=%.3e alpha_outer=%.6e u_zero=%.6f | closure=%.2e\n",
               st_epriii.N_outer, st_epriii.dN_outer_dFz, st_epriii.alpha_par_outer, st_epriii.u_zero_surface,
               st_epriii.alpha_par_closure_err);
        CHECK(isfinite(st_epriii.u_zero_surface) && fabs(st_epriii.u_zero_surface - 2.4327) < 1e-3,
              "EPR-III interatomic surface ends where the orbital changes sign");
        CHECK(st_epriii.N_outer > 1.2e-5 && st_epriii.N_outer < 1.3e-5,
              "EPR-III population beyond the zero surface is reported, not assigned to an atom");
        CHECK(fabs(st_epriii.dN_outer_dFz) < 1e-12, "outer region exchanges no population with the field by symmetry");
        CHECK(st_epriii.alpha_par_outer < -5e-4 && st_epriii.alpha_par_outer > -1.5e-3,
              "outer region carries its own share of the dipole response");
        CHECK(fabs(st_epriii.alpha_par_closure_err) < 1e-9, "EPR-III closure over the atoms and the outer region");
        CHECK(fabs((st_epriii.alpha_par_aim_sum - st_epriii.alpha_par_outer) - st_epriii.alpha_par_ff) > 5e-4,
              "without the outer region the closure would fail: the regions beyond are real");
        CHECK(st_epriii.E_aim_closure_err < 1e-10, "EPR-III L_chem energy closure over all regions");

        /* A density without a zero surface keeps one region per atom: nothing beyond, no end of the surface. */
        {
            aim_stark_closure_report st_ccpvdz;
            CHECK(aim_eval_stark_closure(ctx, 2, Z_ion, m_h2p, xyz_ion, "cc-pvdz", 1, 0, &st_ccpvdz) == AIM_OK,
                  "H2+ cc-pVDZ Stark closure");
            printf("H2+ cc-pVDZ GTO FCI: E0=%.7f alpha_par=%.4f closure=%.2e N_outer=%.1e\n",
                   st_ccpvdz.E0_ha, st_ccpvdz.alpha_par_ff, st_ccpvdz.alpha_par_closure_err, st_ccpvdz.N_outer);
            CHECK(st_ccpvdz.N_outer == 0.0 && st_ccpvdz.dN_outer_dFz == 0.0 && st_ccpvdz.alpha_par_outer == 0.0 &&
                  isnan(st_ccpvdz.u_zero_surface), "no zero surface: nothing beyond the atoms");
            CHECK(fabs(st_ccpvdz.alpha_par_closure_err) < 1e-9, "cc-pVDZ closure over the two atoms");
            CHECK(fabs(st_ccpvdz.alpha_par_ff - st_ccpvdz.alpha_par_sos) < 1e-6, "cc-pVDZ alpha_ff == alpha_sos");
        }
        CHECK(st_epriii.c2_par_exact < -2.3 && st_epriii.c2_par_bader_negT > 0.2,
              "EPR-III Bader -T wrong sign matches ETO");

        CHECK(aim_eval_stark_closure(ctx, 2, Z_ion, m_h2p, xyz_ion, "cc-pvdz", 0, 1, &st_neo_h2p) == AIM_OK,
              "H2+ NEO-FCI Stark closure");
        CHECK(aim_eval_stark_closure(ctx, 2, Z_ion, m_hdp, xyz_ion, "cc-pvdz", 0, 1, &st_neo_hdp) == AIM_OK,
              "HD+ NEO-FCI Stark closure");
        (void)m_d2p;
        printf("NEO-FCI CM-frame: H2+ E0=%.6f T_nuc=%.5f mu_z0=%.5f | HD+ E0=%.6f T_nuc=%.5f mu_z0=%.5f shift_err=%.2e\n",
               st_neo_h2p.E0_ha, st_neo_h2p.T_nuc_ha, st_neo_h2p.mu_z0_au,
               st_neo_hdp.E0_ha, st_neo_hdp.T_nuc_ha, st_neo_hdp.mu_z0_au,
               st_neo_hdp.alpha_par_origin_shift_err);
        CHECK(fabs(st_neo_h2p.mu_z0_au) < 1e-9, "H2+ permanent dipole == 0");
        CHECK(fabs(st_neo_hdp.mu_z0_au) > 0.25, "HD+ CM-frame permanent dipole != 0");
        CHECK(fabs(st_neo_hdp.alpha_par_origin_shift_err) < 1e-6, "HD+ ion CM-frame +10 bohr shift invariant");
        CHECK(st_neo_hdp.T_nuc_ha < st_neo_h2p.T_nuc_ha, "T_nuc(HD+) < T_nuc(H2+) mass scaling");
    }

    /* NEO-HF cross-code controls using equal bases, masses and geometries.
     * The external openLOWDIN calculations use one particle per quantum
     * nuclear site and the molecular charge stated in each fixture. */
    {
        const double z[2] = {1, 1}, xyz[6] = {0, 0, -1, 0, 0, 1};
        const int32_t centers[2] = {0, 1};
        const double masses[2] = {AIM_M_PROTON_AU, AIM_M_PROTON_AU};
        aim_neo_hf_result r;
        CHECK(aim_run_neo_hf(ctx, 2, z, xyz, 1, 2, centers, masses, "cc-pvdz", "prot-sp-iso", &r) == AIM_OK &&
              fabs(r.energy_ha - (-0.512813250108)) < 1e-8, "H2+ NEO-HF agrees with openLOWDIN");

        const double z_water[3] = {8, 1, 1};
        double xyz_water[9] = {0, -0.076, 0,  0.867, 0.601, 0,  -0.867, 0.601, 0};
        for (int i = 0; i < 9; i++) xyz_water[i] /= AIM_BOHR_TO_ANGSTROM; /* angstrom to bohr */
        const int32_t proton = 1;
        CHECK(aim_run_neo_hf(ctx, 3, z_water, xyz_water, 0, 1, &proton, masses, "sto-3g", "prot-sp", &r) == AIM_OK &&
              fabs(r.energy_ha - (-74.841249635630)) < 1e-7,
              "closed-shell water with one quantum proton agrees with openLOWDIN");
    }

    /* 6. Exact c -> inf 4c-NEO-FCI parity & 4-Rung H2+/HD+ Series (Convergence onto Experiment + Joint/Comparator/Spacetime CPs) */
    {
        const double Z_ion[2] = {1.0, 1.0};
        const double m_hdp[2] = {AIM_M_PROTON_AU, AIM_M_DEUTERON_AU};
        const double xyz_ion[6] = {0.0, 0.0, -1.0, 0.0, 0.0, 1.0};
        aim_fci_config c_nr, c_inf;
        aim_fci_config_default(&c_nr);
        c_nr.basis_name = "cc-pvdz"; c_nr.neo_basis_name = "prot-sp-iso";
        c_nr.net_charge = 1; c_nr.multiplicity = 2; c_nr.clamped_bo = 0;
        c_nr.enable_neo_fci = 1; c_nr.enable_relativistic = 0;

        c_inf = c_nr;
        c_inf.enable_relativistic = AIM_FCI_REL_DIRAC_COULOMB_GAUNT;
        c_inf.c_au = 1e9;
        c_inf.finite_nucleus = 0;

        aim_fci_result r_nr = {0}, r_inf = {0}, r_4c = {0};
        CHECK(aim_run_fci(ctx, 2, Z_ion, m_hdp, xyz_ion, &c_nr, &r_nr) == AIM_OK, "HD+ GTO NR NEO-FCI");
        CHECK(aim_run_fci(ctx, 2, Z_ion, m_hdp, xyz_ion, &c_inf, &r_inf) == AIM_OK, "HD+ GTO 4c-NEO-FCI (c->inf)");
        double nr_inf_diff = fabs(r_inf.energies_ha[0] - r_nr.energies_ha[0]);
        printf("4c->NR parity check on HD+ GTO NEO-FCI: NR=%.10f 4c(c->inf)=%.10f |diff|=%.2e\n",
               r_nr.energies_ha[0], r_inf.energies_ha[0], nr_inf_diff);
        CHECK(nr_inf_diff < 1e-8, "4c NEO-FCI recovers NR NEO-FCI to < 1e-8 Ha as c -> inf");

        c_inf.enable_relativistic = AIM_FCI_REL_RKB_LL;
        c_inf.c_au = AIM_C_AU;
        c_inf.finite_nucleus = 1;
        CHECK(aim_run_fci(ctx, 2, Z_ion, m_hdp, xyz_ion, &c_inf, &r_4c) == AIM_OK, "HD+ GTO positive-energy RKB, large-component Coulomb");
        double rel_shift = r_4c.energies_ha[0] - r_nr.energies_ha[0];
        printf("HD+ GTO RKB large-component Coulomb: E0=%.9f rel_shift=%.3e sm_e=%.3e sm_n=%.3e | T_H=%.5f > T_D=%.5f | diamagnetic shielding=(%.3f, %.3f) ppm\n",
               r_4c.energies_ha[0], rel_shift, r_4c.small_comp_elec, r_4c.small_comp_nuc,
               r_4c.nuclear_species_kinetic_ha[0], r_4c.nuclear_species_kinetic_ha[1],
               r_4c.nmr_sigma_dia_ppm[0], r_4c.nmr_sigma_dia_ppm[1]);
        CHECK(rel_shift < -1e-6 && r_4c.small_comp_elec > 1e-6 && r_4c.small_comp_nuc > 0.0,
              "4c GTO NEO-FCI relativistic shift & small-component fractions");
        CHECK(r_4c.nuclear_species_kinetic_ha[1] < r_4c.nuclear_species_kinetic_ha[0],
              "HD+ quantum nuclear T_D < T_H");
        /* Each diamagnetic contribution is proportional to the positive <1/r_eN>.
         * Its value alone cannot determine the total isotropic shielding. */
        CHECK(isfinite(r_4c.nmr_sigma_dia_ppm[0]) && isfinite(r_4c.nmr_sigma_dia_ppm[1]) &&
              r_4c.nmr_sigma_dia_ppm[0] > 0.0 && r_4c.nmr_sigma_dia_ppm[1] > 0.0 &&
              isnan(r_4c.nmr_sigma_iso_ppm[0]) && isnan(r_4c.nmr_sigma_iso_ppm[1]),
              "HD+ correlated diamagnetic terms reported separately from unavailable total shielding");
        aim_fci_result_free(&r_nr); aim_fci_result_free(&r_inf); aim_fci_result_free(&r_4c);

        aim_h2p_series_report series[2];
        int32_t series_status[2];
        /* The two isotope series own the AIM worker budget; their child contexts stay serial. */
        aim_ctx_destroy(ctx);
        ctx = NULL;
        run_h2p_series_jobs(series, series_status);
        for (int is_hd = 0; is_hd <= 1; ++is_hd) {
            CHECK(series_status[is_hd] == AIM_OK, "aim_eval_h2p_hd_series");
            aim_h2p_series_report rep = series[is_hd];
            const aim_h2p_series_rung *r0 = &rep.rungs[0];
            const aim_h2p_series_rung *r1 = &rep.rungs[1];
            const aim_h2p_series_rung *r2 = &rep.rungs[2];
            const aim_h2p_series_rung *r3 = &rep.rungs[3];
            printf("%s Series: Exp=%.8f | R0_err=%.2e | R1_err=%.2e | R2_err=%.2e | R3_err=%.2e Ha (<R>=%.5f, nu01=%.2f cm^-1)\n",
                   is_hd ? "HD+" : "H2+", rep.E_exp_ha,
                   r0->abs_err_vs_exp_ha, r1->abs_err_vs_exp_ha, r2->abs_err_vs_exp_ha, r3->abs_err_vs_exp_ha,
                   r3->exp_R_bohr, r3->nu01_cm1);
            /* Independent nonadiabatic NR J=0, v=0 references, Table III in
             * Hijikata, Nakashima & Nakatsuji, JCP 130, 024102 (2009).
             * The zero is separated bare nuclei plus a free electron. */
            const double E_nr_ref = is_hd ? -0.597897968608955 : -0.597139063079175;
            const double nu_nr_ref = is_hd ? 1912.971405 : 2191.099519;
            const double R_nr_ref = is_hd ? 2.054803238 : 2.063913867; /* Table V */
            /* Independent J=0 ground state and J=1 transverse response. The
             * nuclear controls are converged numerical Pauli values (25 radial
             * modes, 12 by 8 prolate functions, two magnetic origins). */
            const double pauli_A = is_hd ? 11.31454756 : 11.302970325;
            const double pauli_B = is_hd ? 11.33019821 : 11.302970325;
            CHECK(rep.sigma_pauli_modes_radial > 0 && rep.sigma_pauli_nxi > 0 &&
                  rep.sigma_pauli_neta > 0 && fabs(rep.sigma_pauli_ground_energy_ha - E_nr_ref) < 1e-9 &&
                  fabs(rep.sigma_pauli_ppm[0] - pauli_A) < 1e-5 &&
                  fabs(rep.sigma_pauli_ppm[1] - pauli_B) < 1e-5,
                  "complete leading Pauli nuclear shielding and independent three-body ground energy");
            /* Kullie, Nogueira & Karr, arXiv:2508.04242, Table IV, ref. 18:
             * (1-g_s/g_e) at g_e=2 and order alpha^2, with all recoil terms. */
            if (!is_hd)
                CHECK(fabs(rep.sigma_pauli_electron_ppm - 20.3552762) < 1e-5 &&
                      fabs(rep.sigma_pauli_ppm[0] - rep.sigma_pauli_ppm[1]) < 1e-8,
                      "independent H2+ Pauli spin-g reference and equivalent nuclear sites");
            else
                CHECK(isfinite(rep.sigma_pauli_electron_ppm) && rep.sigma_pauli_ppm[1] > rep.sigma_pauli_ppm[0],
                      "resolved H/D isotope shift in the nuclear spin response");
            CHECK(isnan(r2->nmr_sigma_A_ppm) && isnan(r2->nmr_sigma_B_ppm) &&
                  isnan(r3->nmr_sigma_A_ppm) && isnan(r3->nmr_sigma_B_ppm),
                  "DVR rungs expose their own calculated operators separately from the independent Pauli result");
            /* Babb, arXiv:atom-ph/9509003, Table I. Both clamped centers
             * see the same electronic state at R=2, regardless of isotope. */
            CHECK(fabs(r0->nmr_sigma_A_ppm - 11.4296) < 0.05 &&
                  fabs(r0->nmr_sigma_B_ppm - 11.4296) < 0.05,
                  "clamped NR isotropic orbital shielding reproduces the tabulated electronic response");
            CHECK(fabs(r2->E0_ha - E_nr_ref) < 2e-5 &&
                  fabs(r2->nu01_cm1 - nu_nr_ref) < 25.0 && fabs(r2->exp_R_bohr - R_nr_ref) < 0.02,
                  "nonadiabatic NR ground energy, mean separation and J=0 vibrational interval");
            CHECK(r0->abs_err_vs_exp_ha > 4e-3 && r2->abs_err_vs_exp_ha < 2e-5 &&
                  r3->abs_err_vs_exp_ha < r2->abs_err_vs_exp_ha,
                  "finite nuclear motion and relativistic correction improve the ground energy over the clamped reference");
            CHECK(fabs(r3->exp_R_bohr - rep.R_exp_bohr) < 0.02 && fabs(r3->nu01_cm1 - rep.nu01_exp_cm1) < 25.0,
                  "Joint mean separation and fundamental agree with the three-body and spectroscopic references");
            CHECK(r2->matrix_energy_closure_err_ha < 1e-9 && r3->matrix_energy_closure_err_ha < 1e-9,
                  "independent joint kinetic and potential expectations reproduce the field-free and finite-field eigenvalues");
            CHECK(r2->lchem_energy_closure_err < 1e-8 && r3->lchem_energy_closure_err < 1e-8 &&
                  fabs(r2->regional_c2_par[0] + r2->regional_c2_par[1] - r2->stark_c2_exact_par) < 1e-4 &&
                  fabs(r3->regional_c2_par[0] + r3->regional_c2_par[1] - r3->stark_c2_exact_par) < 1e-4,
                  "separate regional energies and their summed curvature close against the joint energy derivatives");
            const double dia_to_inv_r = 3.0 * AIM_C_AU * AIM_C_AU / 1e6;
            const double V_ne = -dia_to_inv_r * (r2->nmr_sigma_dia_A_ppm + r2->nmr_sigma_dia_B_ppm);
            const double E_components = r2->T_elec_ha + r2->T_nuc_A_ha + r2->T_nuc_B_ha +
                                        r2->exp_inv_R_au + V_ne;
            CHECK(r2->nmr_sigma_dia_A_ppm > 0.0 && r2->nmr_sigma_dia_B_ppm > 0.0 &&
                  fabs(r2->E0_ha - E_components) < 2e-5,
                  "NR kinetic and pair Coulomb expectations reconstruct the joint energy");
            if (!is_hd) {
                CHECK(fabs(r2->nmr_sigma_dia_A_ppm - r2->nmr_sigma_dia_B_ppm) < 1e-3,
                      "identical nuclei have identical diamagnetic expectations");
            }
            CHECK(r3->exp_R_bohr * r3->exp_inv_R_au > 1.0, "Jensen inequality <R><1/R> > 1 in joint quantum wavepacket");
            CHECK(r3->joint_hess_rank == 4 && r3->joint_hess_sig == -2, "Joint collinear CP (4, -2) signature");
            CHECK(fabs((r3->joint_N_A + r3->joint_N_B) - 1.0) < 1e-6, "Joint integration exact normalization");
            CHECK(r3->space_cp_nbrc[0] == 2 && r3->space_cp_nbrc[1] == 1 &&
                  r3->space_cp_nbrc[2] == 0 && r3->space_cp_nbrc[3] == 0 &&
                  r3->spacetime_stationary_rank4 == 3 && r3->spacetime_event_rank4 == 4 && r3->spacetime_event_sig4 == -2,
                  "body-fixed space {2,1,0,0}, stationary rank 3 and coherent spacetime event (4,-2)");
            CHECK(-r0->kinetic_c2_par > 0.0 && r1->stark_c2_model_par < 0.0 &&
                  r3->stark_c2_model_par < 0.0 && fabs(r0->origin_shift_10bohr_err) < 1e-9 &&
                  fabs(r1->origin_shift_10bohr_err) < 1e-9 && fabs(r2->origin_shift_10bohr_err) < 1e-9 &&
                  fabs(r3->origin_shift_10bohr_err) < 1e-9,
                  "Stark curvature and translation invariance of the field derivative of the dipole");
            if (!is_hd) {
                CHECK(fabs(r3->delta_N_BA) < 1e-6, "H2+ symmetric nuclear-site populations");
            } else {
                CHECK(r3->T_nuc_B_ha < r3->T_nuc_A_ha && fabs(r3->comp_line_delta_N_BA) > 1e-4,
                      "HD+ g/u symmetry breaking on classical comparator line and T_D < T_H");
            }
        }
        ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
        CHECK(ctx != NULL, "aim_ctx_create after H2+/HD+ series jobs");
        c_inf.enable_relativistic = AIM_FCI_REL_DIRAC_COULOMB_GAUNT;
        aim_fci_result gaunt = {0};
        CHECK(aim_run_fci(ctx, 2, Z_ion, m_hdp, xyz_ion, &c_inf, &gaunt) == AIM_OK,
              "finite-c Dirac-Coulomb-Gaunt multicomponent qualification");
        CHECK(isfinite(gaunt.energies_ha[0]) && gaunt.small_comp_elec > 0.0 &&
              gaunt.small_comp_nuc > 0.0, "finite-c Gaunt ground state");
        aim_fci_result_free(&gaunt);
    }

    aim_ctx_destroy(ctx);
    printf("PASS: test_fci_stark verified ETO 4c Dirac-Maxwell, 2e ETO FCI, EPR-III, 4c-NEO-FCI & 4-Rung H2+/HD+ Series.\n");
    return 0;
}
