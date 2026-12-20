#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#  define _POSIX_C_SOURCE 200809L
#endif

/*
 * test_4c_allspace_reference.c — One-center, all-space 4c field-energy reference
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_4c_internal.h"
#include "aim_test_4c_field_cli.h"
#include "aim_test_4c_he_2e_fixture.h"
#include "aim_test_spinor.h"

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef AIM_BINARY_DIR
#define AIM_BINARY_DIR "."
#endif

enum {
    REF_N = AIM_4C_ALLSPACE_N,
    REF_T = AIM_4C_ALLSPACE_T_DIRAC_SIGNED,
    REF_VNE_ENDPOINT = AIM_4C_ALLSPACE_VNE_ENDPOINT,
    REF_VNE_FIELD = AIM_4C_ALLSPACE_VNE_FIELD,
    REF_C_ENDPOINT = AIM_4C_ALLSPACE_C_ENDPOINT,
    REF_C_VOLUME = AIM_4C_ALLSPACE_C_VOLUME,
    REF_G_ENDPOINT = AIM_4C_ALLSPACE_G_ENDPOINT,
    REF_G_VOLUME = AIM_4C_ALLSPACE_G_VOLUME,
    REF_R_ENDPOINT = AIM_4C_ALLSPACE_R_ENDPOINT,
    REF_R_VOLUME = AIM_4C_ALLSPACE_R_VOLUME,
    REF_B_ENDPOINT = AIM_4C_ALLSPACE_B_ENDPOINT,
    REF_B_VOLUME = AIM_4C_ALLSPACE_B_VOLUME,
    REF_COUNT = AIM_4C_ALLSPACE_N_VALUES
};

static int g_fail;

static int close_scaled(double got, double want, double abs_tol, double rel_tol)
{
    return isfinite(got) && isfinite(want) &&
           fabs(got - want) <= abs_tol + rel_tol * fmax(fabs(got), fabs(want));
}

#define CHECK(cond, ...)                                                        \
    do {                                                                        \
        if (!(cond)) {                                                          \
            fprintf(stderr, "FAIL %s:%d: ", __FILE__, __LINE__);               \
            fprintf(stderr, __VA_ARGS__);                                       \
            fputc('\n', stderr);                                                \
            g_fail = 1;                                                         \
        }                                                                       \
    } while (0)

static int verify_single_basin(aim_ctx *ctx, const aim_wfx_4c_density *density)
{
    aim_density_source source;
    int32_t rc = aim_wfx_4c_density_as_source(density, &source);
    CHECK(rc == AIM_OK, "construct the J0 spatial density source (%d)", rc);
    if (rc != AIM_OK) return 0;
    const aim_cp_search_options options = {1e-14, 24.0, 6, 0};
    aim_cp cps[64];
    aim_cp_search_report report;
    rc = aim_search_critical_points_source(ctx, &source, &options, 64, cps, &report);
    const int one = rc == AIM_OK && report.n_written == 1 && report.n_found == 1 && report.euler == 1 &&
                    report.counts_nbrc[0] == 1 && report.counts_nbrc[1] == 0 &&
                    report.counts_nbrc[2] == 0 && report.counts_nbrc[3] == 0;
    CHECK(one, "stationary J0 has one isolated attractor and (n,b,r,c)=(1,0,0,0), rc=%d counts=%d,%d,%d,%d",
          rc, report.counts_nbrc[0], report.counts_nbrc[1], report.counts_nbrc[2], report.counts_nbrc[3]);
    return one;
}

static int compare_integrals(aim_ctx *ctx, const aim_wfx_4c_density *density, const char *label,
                             int check_native_manifest)
{
    aim_4c_allspace_field_result field;
    memset(&field, 0, sizeof(field));
    int32_t rc = aim_wfx_4c_bie_allspace_field(density, &field);
    CHECK(rc == AIM_OK, "%s all-space pair/kinetic evaluator converges (%d)", label, rc);
    if (rc != AIM_OK) return 0;
    int32_t wfx_state = -1, source_root = -1, source_symmetry = -1;
    char density_kind[64] = {0};
    double electron_count = NAN, rdm_trace = NAN;
    rc = aim_wfx_4c_density_get_state(density, &wfx_state, density_kind, (int32_t)sizeof(density_kind),
                                      &source_root, &source_symmetry, &electron_count, &rdm_trace);
    CHECK(rc == AIM_OK && wfx_state > 0 && density_kind[0] != '\0' &&
          isfinite(electron_count) && isfinite(rdm_trace),
          "%s selected source identity and finite trace are reported (%d)", label, rc);
    if (rc != AIM_OK) return 0;
    printf("%s selected_wfx_state=%d density_kind=%s electrons=%.12g rdm_trace=%.12g "
           "source_root=%d source_symmetry=%d\n",
           label, (int)wfx_state, density_kind, electron_count, rdm_trace, (int)source_root, (int)source_symmetry);
    CHECK(verify_single_basin(ctx, density), "%s project domain is one isolated basin", label);
    const double *values = field.value;
    const double *errors = field.error;

    double ref_n = NAN, ref_t = NAN, ref_vne = NAN, dipole[3] = {NAN, NAN, NAN};
    rc = aim_4c_mol_ref_1e(ctx, density, &ref_n, &ref_t, &ref_vne, dipole);
    CHECK(rc == AIM_OK, "%s independent one-electron whole-space reference (%d)", label, rc);
    double ref_dc = NAN, ref_dcg = NAN, ref_dcb = NAN;
    if (rc == AIM_OK) {
        CHECK(aim_4c_mol_ref_energy(ctx, density, AIM_4C_BIE_COULOMB, &ref_dc) == AIM_OK,
              "%s independent Dirac-Coulomb molecular reference", label);
        CHECK(aim_4c_mol_ref_energy(ctx, density, AIM_4C_BIE_GAUNT, &ref_dcg) == AIM_OK,
              "%s independent Dirac-Coulomb-Gaunt molecular reference", label);
        CHECK(aim_4c_mol_ref_energy(ctx, density, AIM_4C_BIE_BREIT, &ref_dcb) == AIM_OK,
              "%s independent full-Breit molecular reference", label);
    }
    const double ref_ee_c = ref_dc - ref_t - ref_vne;
    const double ref_ee_g = ref_dcg - ref_dc;
    const double ref_ee_r = ref_dcb - ref_dcg;
    const double ref_ee_b = ref_dcb - ref_dc;
    const double targets[REF_COUNT] = {ref_n, ref_t, ref_vne, ref_vne,
                                       ref_ee_c, ref_ee_c, ref_ee_g, ref_ee_g,
                                       ref_ee_r, ref_ee_r, ref_ee_b, ref_ee_b};
    const char *const names[REF_COUNT] = {"N", "signed_T", "Vne_endpoint", "Vne_field",
                                          "C_endpoint", "C_volume", "G_endpoint", "G_volume",
                                          "R_endpoint", "R_volume", "Breit_endpoint", "Breit_volume"};
    for (int32_t k = 0; k < REF_COUNT; ++k) {
        const double tolerance = 5e-8 + 8.0 * errors[k];
        CHECK(close_scaled(values[k], targets[k], tolerance, 0.0),
              "%s %s %.16g vs independent whole-molecule %.16g (quadrature delta %.3e)",
              label, names[k], values[k], targets[k], errors[k]);
    }
    const double field_pair = values[REF_C_VOLUME] + values[REF_B_VOLUME];
    const double full_field_energy = values[REF_T] + values[REF_VNE_FIELD] + field_pair;
    const double full_error = errors[REF_T] + errors[REF_VNE_FIELD] + errors[REF_C_VOLUME] + errors[REF_B_VOLUME];
    CHECK(close_scaled(full_field_energy, ref_dcb, 5e-8 + 8.0 * full_error, 0.0),
          "%s signed T plus all-space Coulomb/direct Breit field volumes closes to independent full-Breit molecular energy",
          label);
    CHECK(close_scaled(values[REF_B_VOLUME], values[REF_G_VOLUME] + values[REF_R_VOLUME], 2e-11, 2e-10),
          "%s direct Breit volume reconciles with its separately accumulated pair channels", label);

    if (check_native_manifest) {
        double native_operator_reference[4] = {NAN, NAN, NAN, NAN};
        CHECK(aim_4c_mol_ref_native_terms(ctx, density, native_operator_reference) == AIM_OK,
              "%s verifies the selected state-bound complete native operator record", label);
        CHECK(density->native_op_has_classes && density->native_op_classes[0] == 1 &&
              density->native_op_classes[1] == 1 && density->native_op_classes[2] == 1 &&
              density->native_op_classes[3] == 1 && strcmp(density->native_ss_model, "NONE") == 0,
              "%s host manifest declares the fully retained DCB pair operator", label);
        double native_one = NAN, native_two = NAN, native_total = NAN;
        int have_one = 0, have_two = 0, have_total = 0;
        for (int32_t i = 0; i < density->n_native_terms; ++i) {
            const char *name = density->native_term_names + (size_t)i * density->native_term_stride;
            if (strcmp(name, "one_electron") == 0) { native_one = density->native_term_values[i]; have_one = 1; }
            else if (strcmp(name, "two_electron") == 0) { native_two = density->native_term_values[i]; have_two = 1; }
            else if (strcmp(name, "total") == 0) { native_total = density->native_term_values[i]; have_total = 1; }
            else if (strcmp(name, "nuclear_repulsion") == 0 && density->native_term_values[i] != 0.0) {
                CHECK(0, "%s one-center host has no nuclear-repulsion contribution", label);
            } else if (strcmp(name, "small_small_model") == 0 && density->native_term_values[i] != 0.0) {
                CHECK(0, "%s host has no separate small-small model contribution", label);
            } else if (strcmp(name, "total") != 0 && strcmp(name, "one_electron") != 0 &&
                       strcmp(name, "two_electron") != 0 && strcmp(name, "nuclear_repulsion") != 0 &&
                       strcmp(name, "small_small_model") != 0 && density->native_term_values[i] != 0.0) {
                CHECK(0, "%s host contains an unevaluated nonzero term %s", label, name);
            }
        }
        CHECK(have_one && have_two && have_total, "%s native manifest has one_electron, two_electron and total", label);
        if (have_one && have_two && have_total) {
            CHECK(close_scaled(values[REF_T] + values[REF_VNE_FIELD], native_one, 8e-8, 0.0),
                  "%s integrated one-electron channel vs host aggregate term", label);
            CHECK(close_scaled(field_pair, native_two, 8e-8, 0.0) &&
                      close_scaled(field_pair, native_operator_reference[2], 8e-8, 0.0),
                  "%s integrated full pair-field aggregate vs host two-electron term", label);
            CHECK(close_scaled(full_field_energy, native_total, 1e-7, 0.0),
                  "%s integrated field energy vs host native total", label);
            printf("%s native aggregate one_electron=%.15g two_electron=%.15g total=%.15g; "
                   "field residual=%.3e (no host Gaunt/retardation split inferred)\n",
                   label, native_one, native_two, native_total, full_field_energy - native_total);
        }
    }
    printf("%s field integrals N=%.15g T_Dirac_signed=%.15g Vne=%.15g Coulomb=%.15g Gaunt=%.15g "
           "retardation=%.15g Breit=%.15g E_field=%.15g E_reference=%.15g delta=%+.3e\n",
           label, values[REF_N], values[REF_T], values[REF_VNE_FIELD], values[REF_C_VOLUME],
           values[REF_G_VOLUME], values[REF_R_VOLUME], values[REF_B_VOLUME], full_field_energy, ref_dcb,
           full_field_energy - ref_dcb);
    printf("%s selector=stationary_3D_J0; M1=open; kinetic=signed_rest_subtracted_Dirac; "
           "active_2rdm_cumulant=%s; regional_kinetic_K2=open; "
           "joint_quantum_nuclear=not_applicable; worldtube=not_applicable\n",
           label, density->has_active_2rdm ? "present" : "absent_determinant_pair_only");
    printf("%s compactified radial order=%d angular points=%d dN=%.3e dT=%.3e dVne=(%.3e,%.3e) "
           "dC=(%.3e,%.3e) dG=(%.3e,%.3e) dR=(%.3e,%.3e) dBreit=(%.3e,%.3e)\n",
           label, (int)field.radial_order, (int)field.angular_points, errors[REF_N], errors[REF_T], errors[REF_VNE_ENDPOINT], errors[REF_VNE_FIELD],
           errors[REF_C_ENDPOINT], errors[REF_C_VOLUME], errors[REF_G_ENDPOINT], errors[REF_G_VOLUME],
           errors[REF_R_ENDPOINT], errors[REF_R_VOLUME], errors[REF_B_ENDPOINT], errors[REF_B_VOLUME]);
    return !g_fail;
}

static aim_wfx_4c_density *load_synthetic_state(const char *path, int two_electron)
{
    int32_t status = AIM_OK;
    aim_wfx_4c_density *density = two_electron
        ? aim_wfx_4c_density_load_state(path, 1, "DHF", &status)
        : aim_wfx_4c_density_load_state(path, 1, "CI_UNRELAXED", &status);
    CHECK(density && status == AIM_OK, "%s synthetic WFX state loads (%d)", two_electron ? "two-electron" : "one-electron", status);
    if (density) {
        CHECK(!density->has_active_2rdm && !density->pair_unavailable,
              "%s fixture is a supported determinant-only pair state", two_electron ? "two-electron" : "one-electron");
    }
    return density;
}

static int project_field_route(aim_ctx *ctx, const char *source_wfx, double expected_energy)
{
    if (!aim_has_hdf5()) {
        puts("4c project route skipped because HDF5 is unavailable");
        return 1;
    }
    char field_h5[1024], component_h5[1024], roundtrip_wfx[1024], roundtrip_h5[1024], bie_off_h5[1024];
    char json[1024], json_h5[1024];
    char cli_out[65536];
    (void)snprintf(field_h5, sizeof(field_h5), "%s/test_4c_field_project.aimh5", AIM_BINARY_DIR);
    (void)snprintf(component_h5, sizeof(component_h5), "%s/test_4c_component_project.aimh5", AIM_BINARY_DIR);
    (void)snprintf(roundtrip_wfx, sizeof(roundtrip_wfx), "%s/test_4c_field_project_rt.wfx", AIM_BINARY_DIR);
    (void)snprintf(roundtrip_h5, sizeof(roundtrip_h5), "%s/test_4c_field_project_rt.aimh5", AIM_BINARY_DIR);
    (void)snprintf(bie_off_h5, sizeof(bie_off_h5), "%s/test_4c_field_project_bie_off.aimh5", AIM_BINARY_DIR);
    (void)snprintf(json, sizeof(json), "%s/test_4c_field_project.json", AIM_BINARY_DIR);
    (void)snprintf(json_h5, sizeof(json_h5), "%s/test_4c_field_project_json.aimh5", AIM_BINARY_DIR);
    (void)remove(field_h5); (void)remove(component_h5); (void)remove(roundtrip_wfx);
    (void)remove(roundtrip_h5); (void)remove(bie_off_h5); (void)remove(json); (void)remove(json_h5);

    int32_t rc = aim_wfx_to_h5(source_wfx, field_h5);
    CHECK(rc == AIM_OK, "import one-electron 4c state for field project route (%d)", rc);
    int32_t n_cps = 0, n_atoms = 0;
    if (rc == AIM_OK) {
        rc = aim_ctx_set_param_str(ctx, "basin.bie_partition", "auto", NULL, 0);
        CHECK(rc == AIM_OK, "select automatic four-component partition routing (%d)", rc);
    }
    if (rc == AIM_OK) {
        rc = aim_h5_run_project(ctx, field_h5, AIM_H5_BIE_AUTO, 0, &n_cps, &n_atoms);
        CHECK(rc == AIM_OK && n_cps >= 1 && n_atoms == 1,
              "automatic project entry writes the verified one-basin field route (rc=%d cps=%d atoms=%d)",
              rc, n_cps, n_atoms);
    }
    char partition[64] = {0};
    if (rc == AIM_OK) {
        CHECK(aim_h5_read_bie_partition(field_h5, partition, sizeof(partition), NULL) == AIM_OK &&
                  strcmp(partition, AIM_BIE_PARTITION_PUNCTURED_MAXWELL_FIELD) == 0,
              "automatic project records the canonical one-basin field partition token");
        aim_h5_bie_status_record bie_status;
        CHECK(aim_h5_read_bie_status(field_h5, &bie_status) == AIM_OK &&
                  strcmp(bie_status.status, "available") == 0 && bie_status.recorded == 1 &&
                  bie_status.inferred == 0,
              "automatic four-component field route records BIE availability");
        int32_t rows = 0, has_bie = 0;
        aim_atom_result field_row;
        aim_basin_error field_error;
        memset(&field_row, 0, sizeof(field_row));
        memset(&field_error, 0, sizeof(field_error));
        CHECK(aim_h5_read_basins(field_h5, &rows, &has_bie, 1, &field_row, &field_error) == AIM_OK &&
                  rows == 1 && has_bie == 1 && close_scaled(field_row.E_BIE, expected_energy, 2e-7, 0.0) &&
                  isnan(field_row.G) && isnan(field_row.K) && isfinite(field_row.V_BIE),
              "the field row matches the independent one-electron whole-space operator energy");
        aim_h5_4c_field_record field_record;
        const int32_t field_record_rc = aim_h5_read_4c_field_record(field_h5, &field_record);
        CHECK(field_record_rc == AIM_OK && field_record.operator_flag == AIM_4C_BIE_COULOMB &&
                  strcmp(field_record.kinetic, "signed_rest_subtracted_Dirac") == 0 &&
                  strcmp(field_record.selector_effective_id, "J0_space") == 0 &&
                  strcmp(field_record.selector_representation_id, "dirac_4c") == 0 &&
                  field_record.selector_registry_marks[0] == AIM_MARK_OPEN &&
                  field_record.selector_marks_met == 4 &&
                  strcmp(field_record.density_kind, "CI_UNRELAXED") == 0 &&
                  field_record.selected_wfx_state == 1 && field_record.native_status == 0,
              "field record exposes the bound operator, source state and actual J0 selector marks (%d)",
              field_record_rc);
        if (field_record_rc == AIM_OK) {
            CHECK(close_scaled(field_record.value[AIM_H5_4C_FIELD_N], field_record.reference_N, 2e-8, 0.0) &&
                      close_scaled(field_record.value[AIM_H5_4C_FIELD_T_DIRAC_SIGNED],
                                   field_record.reference_T_dirac, 2e-8, 2e-10) &&
                      close_scaled(field_record.value[AIM_H5_4C_FIELD_VNE_FIELD],
                                   field_record.reference_V_ne, 2e-8, 2e-10) &&
                      close_scaled(field_record.field_E_coulomb, field_row.E_BIE, 2e-8, 2e-10),
                  "field readback preserves raw channels and their independent molecular reference");
            CHECK(isnan(field_record.native_host_terms[0]) && isnan(field_record.native_aim_terms[0]) &&
                      isnan(field_record.native_host_minus_aim[0]),
                  "a one-electron project without a native manifest does not fabricate native terms");
        }
        int32_t aom_groups = -1;
        CHECK(aim_h5_read_aom_status(field_h5, 0, NULL, &aom_groups) == AIM_OK && aom_groups == 0,
              "the field route does not report an AOM quantity that it did not compute");

        int cli_rc = aim_test_4c_verify_audit(field_h5, cli_out, sizeof(cli_out));
        CHECK(cli_rc == 0 && strstr(cli_out, "field_energy_closure=passed") != NULL &&
                  strstr(cli_out, "field_native_status=0") != NULL &&
                  strstr(cli_out, "native_terms=unresolved") != NULL &&
                  strstr(cli_out, "status=partial") != NULL,
              "CLI field audit passes independent closure and reports unavailable native terms as partial (rc=%d): %s",
              cli_rc, cli_out);

        rc = aim_wfx_to_h5(source_wfx, bie_off_h5);
        CHECK(rc == AIM_OK, "import a fresh source for the BIE-off field selector check (%d)", rc);
        if (rc == AIM_OK) {
            rc = aim_ctx_set_param_str(ctx, "basin.bie_partition",
                                       AIM_BIE_PARTITION_PUNCTURED_MAXWELL_FIELD, NULL, 0);
            CHECK(rc == AIM_OK, "select explicit field partition for the BIE-off refusal (%d)", rc);
        }
        if (rc == AIM_OK) {
            rc = aim_h5_run_project(ctx, bie_off_h5, 0, 0, &n_cps, &n_atoms);
            CHECK(rc == AIM_ERR_ARG,
                  "a named field partition cannot be selected when compute_bie is off (%d)", rc);
            aim_h5_4c_field_record no_field_record;
            CHECK(aim_h5_read_bie_partition(bie_off_h5, partition, sizeof(partition), NULL) == AIM_ERR_UNSUPPORTED &&
                      aim_h5_read_4c_field_record(bie_off_h5, &no_field_record) == AIM_ERR_UNSUPPORTED,
                  "the BIE-off refusal does not write an energy token or field diagnostics");
        }

        rc = aim_ctx_set_param_str(ctx, "basin.bie_partition",
                                   AIM_BIE_PARTITION_PUNCTURED_MAXWELL_RAY, NULL, 0);
        CHECK(rc == AIM_OK, "select incompatible scalar partition on an existing 4c project (%d)", rc);
        if (rc == AIM_OK) {
            rc = aim_h5_run_project(ctx, field_h5, AIM_H5_BIE_ON, 0, &n_cps, &n_atoms);
            CHECK(rc == AIM_ERR_UNSUPPORTED, "reject unsupported scalar route before changing field data (%d)", rc);
            CHECK(aim_h5_read_bie_status(field_h5, &bie_status) == AIM_OK &&
                      strcmp(bie_status.status, "available") == 0 && bie_status.recorded == 1 &&
                      bie_status.inferred == 0 &&
                      aim_h5_read_bie_partition(field_h5, partition, sizeof(partition), NULL) == AIM_OK &&
                      strcmp(partition, AIM_BIE_PARTITION_PUNCTURED_MAXWELL_FIELD) == 0,
                  "an incompatible rerun leaves the earlier recorded field result intact");
        }
        (void)aim_ctx_set_param_str(ctx, "basin.bie_partition", "auto", NULL, 0);
        rc = aim_h5_to_wfx(field_h5, roundtrip_wfx);
        CHECK(rc == AIM_OK, "write field partition through the WFX summary (%d)", rc);
        if (rc == AIM_OK) rc = aim_wfx_to_h5(roundtrip_wfx, roundtrip_h5);
        CHECK(rc == AIM_OK &&
                  aim_h5_read_bie_partition(roundtrip_h5, partition, sizeof(partition), NULL) == AIM_OK &&
                  strcmp(partition, AIM_BIE_PARTITION_PUNCTURED_MAXWELL_FIELD) == 0,
              "WFX roundtrip retains the field partition token (%d)", rc);
        if (rc == AIM_OK) {
            aim_h5_4c_field_record token_record;
            CHECK(aim_h5_read_4c_field_record(roundtrip_h5, &token_record) == AIM_ERR_UNSUPPORTED,
                  "WFX token roundtrip does not fabricate missing field diagnostics");
        }
        cli_rc = aim_test_4c_verify_audit(roundtrip_wfx, cli_out, sizeof(cli_out));
        CHECK(cli_rc == 0 && strstr(cli_out, "field_diagnostics=unavailable") != NULL &&
                  strstr(cli_out, "field_diagnostics_unavailable") != NULL &&
                  strstr(cli_out, "status=partial") != NULL,
              "CLI WFX token-only audit remains partial without field diagnostics (rc=%d): %s", cli_rc, cli_out);

        rc = aim_json_export_file(field_h5, json);
        CHECK(rc == AIM_OK, "write field partition through the JSON summary (%d)", rc);
        if (rc == AIM_OK) rc = aim_json_import_to_h5(json, json_h5);
        CHECK(rc == AIM_OK &&
                  aim_h5_read_bie_partition(json_h5, partition, sizeof(partition), NULL) == AIM_OK &&
                  strcmp(partition, AIM_BIE_PARTITION_PUNCTURED_MAXWELL_FIELD) == 0,
              "JSON roundtrip retains the field partition token (%d)", rc);
        if (rc == AIM_OK) {
            aim_h5_4c_field_record token_record;
            CHECK(aim_h5_read_4c_field_record(json_h5, &token_record) == AIM_OK &&
                      token_record.operator_flag == field_record.operator_flag &&
                      token_record.value[AIM_H5_4C_FIELD_T_DIRAC_SIGNED] ==
                          field_record.value[AIM_H5_4C_FIELD_T_DIRAC_SIGNED] &&
                      token_record.error[AIM_H5_4C_FIELD_VNE_FIELD] == field_record.error[AIM_H5_4C_FIELD_VNE_FIELD],
                  "JSON native HDF5 image roundtrip preserves the field diagnostics");
        }
        cli_rc = aim_test_4c_verify_audit(json, cli_out, sizeof(cli_out));
        CHECK(cli_rc == 0 && strstr(cli_out, "field_energy_closure=passed") != NULL &&
                  strstr(cli_out, "field_native_status=0") != NULL &&
                  strstr(cli_out, "status=partial") != NULL,
              "CLI JSON native-image import preserves field diagnostics and stays partial for unavailable native terms (rc=%d): %s",
              cli_rc, cli_out);
    }

    int32_t component_rc = aim_wfx_to_h5(source_wfx, component_h5);
    CHECK(component_rc == AIM_OK, "import a fresh one-electron 4c state for the component-sum route (%d)", component_rc);
    if (component_rc == AIM_OK) {
        component_rc = aim_ctx_set_param_str(ctx, "basin.bie_partition",
                                             AIM_BIE_PARTITION_TOPOLOGICAL_COMPONENT_SUM, NULL, 0);
        CHECK(component_rc == AIM_OK, "select the explicit component-sum route (%d)", component_rc);
    }
    if (component_rc == AIM_OK) {
        component_rc = aim_h5_run_project(ctx, component_h5, 1, 0, &n_cps, &n_atoms);
        CHECK(component_rc == AIM_OK && n_cps >= 1 && n_atoms == 1,
              "explicit component-sum project route remains available (rc=%d atoms=%d)", component_rc, n_atoms);
    }
    if (component_rc == AIM_OK) {
        CHECK(aim_h5_read_bie_partition(component_h5, partition, sizeof(partition), NULL) == AIM_OK &&
                  strcmp(partition, AIM_BIE_PARTITION_TOPOLOGICAL_COMPONENT_SUM) == 0,
              "component project records its own partition token");
        aim_h5_bie_status_record component_status;
        CHECK(aim_h5_read_bie_status(component_h5, &component_status) == AIM_OK &&
                  strcmp(component_status.status, "available") == 0,
              "the explicit component-sum comparison records BIE availability");
        int32_t rows = 0, has_bie = 0;
        aim_atom_result component_row;
        memset(&component_row, 0, sizeof(component_row));
        CHECK(aim_h5_read_basins(component_h5, &rows, &has_bie, 1, &component_row, NULL) == AIM_OK &&
                  rows == 1 && has_bie == 1 && close_scaled(component_row.E_BIE, expected_energy, 2e-7, 0.0),
              "the explicit component-sum route agrees with the one-basin field energy");
    }

    (void)aim_ctx_set_param_str(ctx, "basin.bie_partition", "auto", NULL, 0);
    (void)remove(field_h5); (void)remove(component_h5); (void)remove(roundtrip_wfx);
    (void)remove(roundtrip_h5); (void)remove(bie_off_h5); (void)remove(json); (void)remove(json_h5);
    return rc == AIM_OK && component_rc == AIM_OK && !g_fail;
}

static int project_dcb_refusal(aim_ctx *ctx, const char *source_wfx)
{
    if (!aim_has_hdf5()) return 1;
    char h5[1024], auto_on_h5[1024], auto_h5[1024];
    (void)snprintf(h5, sizeof(h5), "%s/test_4c_dcb_field_refusal.aimh5", AIM_BINARY_DIR);
    (void)snprintf(auto_on_h5, sizeof(auto_on_h5), "%s/test_4c_dcb_auto_on_refusal.aimh5", AIM_BINARY_DIR);
    (void)snprintf(auto_h5, sizeof(auto_h5), "%s/test_4c_dcb_auto_unavailable.aimh5", AIM_BINARY_DIR);
    (void)remove(h5); (void)remove(auto_on_h5); (void)remove(auto_h5);
    int32_t rc = aim_wfx_to_h5(source_wfx, h5);
    CHECK(rc == AIM_OK, "import DCB state for the unsupported native-manifest refusal (%d)", rc);
    if (rc == AIM_OK) {
        rc = aim_ctx_set_param_str(ctx, "basin.bie_partition", AIM_BIE_PARTITION_PUNCTURED_MAXWELL_FIELD, NULL, 0);
        CHECK(rc == AIM_OK, "select the field route for the unsupported DCB fixture (%d)", rc);
    }
    int32_t n_cps = 0, n_atoms = 0;
    if (rc == AIM_OK) {
        rc = aim_h5_run_project(ctx, h5, 1, 0, &n_cps, &n_atoms);
        CHECK(rc == AIM_ERR_UNSUPPORTED, "DCB field route refuses a state without a complete bound current manifest (%d)", rc);
        char code[128] = {0}, reason[256] = {0};
        CHECK(aim_h5_read_project_refusal(h5, code, sizeof(code), reason, sizeof(reason), NULL) == AIM_OK &&
                  strcmp(code, "field_dcb_operator_not_state_bound") == 0,
              "unsupported DCB field route records its precise refusal (%s: %s)", code, reason);
    }
    (void)aim_ctx_set_param_str(ctx, "basin.bie_partition", "auto", NULL, 0);

    int32_t strict_rc = aim_wfx_to_h5(source_wfx, auto_on_h5);
    CHECK(strict_rc == AIM_OK, "import DCB state for strict AUTO BIE request (%d)", strict_rc);
    if (strict_rc == AIM_OK) {
        strict_rc = aim_h5_run_project(ctx, auto_on_h5, AIM_H5_BIE_ON, 0, &n_cps, &n_atoms);
        CHECK(strict_rc == AIM_ERR_UNSUPPORTED,
              "BIE_ON with automatic partition selection strictly refuses unsupported DCB provenance (%d)", strict_rc);
        aim_h5_bie_status_record bie_status;
        CHECK(aim_h5_read_bie_status(auto_on_h5, &bie_status) == AIM_OK &&
                  strcmp(bie_status.status, "unsupported") == 0 &&
                  strcmp(bie_status.reason, "field_dcb_operator_not_state_bound") == 0,
              "strict automatic DCB refusal records unsupported status and exact reason");
    }

    int32_t auto_rc = aim_wfx_to_h5(source_wfx, auto_h5);
    CHECK(auto_rc == AIM_OK, "import DCB state for automatic field unavailability (%d)", auto_rc);
    if (auto_rc == AIM_OK) {
        auto_rc = aim_h5_run_project(ctx, auto_h5, AIM_H5_BIE_AUTO, 0, &n_cps, &n_atoms);
        CHECK(auto_rc == AIM_OK && n_cps >= 1 && n_atoms == 1,
              "automatic unsupported field route retains the population project without P3 fallback (rc=%d cps=%d atoms=%d)",
              auto_rc, n_cps, n_atoms);
        aim_h5_bie_status_record bie_status;
        CHECK(aim_h5_read_bie_status(auto_h5, &bie_status) == AIM_OK &&
                  strcmp(bie_status.status, "unavailable") == 0 && bie_status.recorded == 1 &&
                  strcmp(bie_status.reason, "field_dcb_operator_not_state_bound") == 0,
              "automatic unsupported field route records its exact metadata reason");
        char partition[64] = {0};
        int32_t rows = 0, has_bie = 1;
        aim_atom_result population_row;
        memset(&population_row, 0, sizeof(population_row));
        CHECK(aim_h5_read_basins(auto_h5, &rows, &has_bie, 1, &population_row, NULL) == AIM_OK &&
                  rows == 1 && has_bie == 0 && isfinite(population_row.N) && isnan(population_row.E_BIE) &&
                  aim_h5_read_bie_partition(auto_h5, partition, sizeof(partition), NULL) == AIM_ERR_UNSUPPORTED,
              "unsupported automatic field routing writes population only and no component-sum energy");
    }
    (void)remove(h5);
    (void)remove(auto_on_h5);
    (void)remove(auto_h5);
    return !g_fail;
}

int main(void)
{
    char path[1024];
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    CHECK(ctx != NULL, "create a serial context");
    if (!ctx) return 1;

    (void)snprintf(path, sizeof(path), "%s/test_4c_allspace_one.wfx", AIM_BINARY_DIR);
    CHECK(aim_test_write_hydrogenic_spinor(path, 0.73, 1, 0.0), "write the existing one-electron spinor generator fixture");
    aim_wfx_4c_density *one = load_synthetic_state(path, 0);
    if (one) {
        (void)compare_integrals(ctx, one, "synthetic_1e_point_nucleus", 0);
        aim_wfx_4c_density_destroy(one);
    }
    double one_energy = NAN;
    int32_t one_status = AIM_OK;
    aim_wfx_4c_density *one_for_project = aim_wfx_4c_density_load_state(path, 1, "CI_UNRELAXED", &one_status);
    if (one_for_project) {
        CHECK(aim_4c_mol_ref_energy(ctx, one_for_project, AIM_4C_BIE_COULOMB, &one_energy) == AIM_OK,
              "one-electron project independent operator energy");
        (void)project_field_route(ctx, path, one_energy);
        aim_wfx_4c_density_destroy(one_for_project);
    } else {
        CHECK(0, "load one-electron project state for integration route (%d)", one_status);
    }
    (void)remove(path);

    char wfx[4096];
    const int fixture_ok = aim_test_4c_he_2e_breit_wfx(wfx, sizeof(wfx));
    CHECK(fixture_ok, "format shared two-electron DCB fixture");
    if (fixture_ok) {
        (void)snprintf(path, sizeof(path), "%s/test_4c_allspace_two.wfx", AIM_BINARY_DIR);
        FILE *fp = fopen(path, "wb");
        CHECK(fp != NULL, "open two-electron fixture file");
        if (fp) {
            const size_t n = strlen(wfx);
            const size_t written = fwrite(wfx, 1u, n, fp);
            const int close_status = fclose(fp);
            CHECK(written == n && close_status == 0, "write two-electron fixture file");
            if (written == n && close_status == 0) {
                aim_wfx_4c_density *two = load_synthetic_state(path, 1);
                if (two) {
                    (void)compare_integrals(ctx, two, "synthetic_2e_point_nucleus", 0);
                    aim_wfx_4c_density_destroy(two);
                }
                (void)project_dcb_refusal(ctx, path);
            }
        }
        (void)remove(path);
    }

    const char *host_path = getenv("AIM_TEST_4C_HE_WFX");
    if (host_path && host_path[0]) {
        int32_t status = AIM_OK;
        aim_wfx_4c_density *host = aim_wfx_4c_density_load_project_state(host_path, &status);
        CHECK(host && status == AIM_OK, "optional immutable ChronusQ He WFX loads through project-state selection (%d)", status);
        if (host) {
            CHECK(strcmp(host->hamiltonian, "4C-DCB") == 0, "optional ChronusQ He declares 4C-DCB");
            (void)compare_integrals(ctx, host, "optional_chronusq_he_dcb", 1);
            aim_wfx_4c_density_destroy(host);
        }
    } else {
        puts("optional ChronusQ He diagnostic not requested; no external fixture is required by this test");
    }
    aim_ctx_destroy(ctx);
    if (g_fail) return 1;
    puts("4c all-space field and independent molecular references passed");
    return 0;
}
