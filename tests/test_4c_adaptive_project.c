/*
 * test_4c_adaptive_project.c -- public adaptive field project and read-only HeH+ replay
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_test_threads.h"
#include "aim_test_4c_chain.h"
#ifdef AIM_CLI_BIN_PATH
#include "aim_test_4c_field_cli.h"
#endif

#include <hdf5.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int failed;
#define CHECK(ok, ...) do { if (!(ok)) { \
    fprintf(stderr, "FAIL line %d: ", __LINE__); \
    fprintf(stderr, __VA_ARGS__); fputc('\n', stderr); failed = 1; \
} } while (0)

static int copy_project(const char *source, const char *destination)
{
    FILE *in = fopen(source, "rb");
    FILE *out = in ? fopen(destination, "wb") : NULL;
    if (!in || !out) { if (in) fclose(in); if (out) fclose(out); return 0; }
    unsigned char buffer[8192];
    int ok = 1;
    for (;;) {
        const size_t got = fread(buffer, 1, sizeof(buffer), in);
        if (got && fwrite(buffer, 1, got, out) != got) { ok = 0; break; }
        if (got < sizeof(buffer)) {
            if (ferror(in)) ok = 0;
            break;
        }
    }
    if (fclose(in) != 0) ok = 0;
    if (fclose(out) != 0) ok = 0;
    if (!ok) (void)remove(destination);
    return ok;
}

static int tamper_i32_dataset(const char *path, const char *dataset_path, size_t index, int32_t value)
{
    hid_t file = H5Fopen(path, H5F_ACC_RDWR, H5P_DEFAULT);
    hid_t dataset = file >= 0 ? H5Dopen2(file, dataset_path, H5P_DEFAULT) : -1;
    hid_t space = dataset >= 0 ? H5Dget_space(dataset) : -1;
    const hssize_t n = space >= 0 ? H5Sget_simple_extent_npoints(space) : -1;
    int32_t data[2] = {0, 0};
    int ok = n == 2 && H5Dread(dataset, H5T_NATIVE_INT32, H5S_ALL, H5S_ALL, H5P_DEFAULT, data) >= 0;
    if (ok) {
        data[index] = value;
        ok = H5Dwrite(dataset, H5T_NATIVE_INT32, H5S_ALL, H5S_ALL, H5P_DEFAULT, data) >= 0;
    }
    if (space >= 0) H5Sclose(space);
    if (dataset >= 0) H5Dclose(dataset);
    if (file >= 0) H5Fclose(file);
    return ok;
}

static int tamper_f64_dataset(const char *path, const char *dataset_path, size_t index, double value)
{
    hid_t file = H5Fopen(path, H5F_ACC_RDWR, H5P_DEFAULT);
    hid_t dataset = file >= 0 ? H5Dopen2(file, dataset_path, H5P_DEFAULT) : -1;
    hid_t space = dataset >= 0 ? H5Dget_space(dataset) : -1;
    const hssize_t n = space >= 0 ? H5Sget_simple_extent_npoints(space) : -1;
    double data[2 * AIM_H5_4C_FIELD_VALUE_COUNT];
    int ok = n == (hssize_t)(2 * AIM_H5_4C_FIELD_VALUE_COUNT) &&
        H5Dread(dataset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, data) >= 0;
    if (ok) {
        data[index] = value;
        ok = H5Dwrite(dataset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, data) >= 0;
    }
    if (space >= 0) H5Sclose(space);
    if (dataset >= 0) H5Dclose(dataset);
    if (file >= 0) H5Fclose(file);
    return ok;
}


/* The optional host replay reads an existing result. The WFX and AIM-H5 must
 * resolve to the same converged ChronusQ SCF and instantaneous DCB operator. */
static void check_native(aim_ctx *ctx, const aim_wfx_4c_density *density, const aim_h5_4c_field_record *record)
{
    aim_wfx_state_identity state;
    double total = NAN, terms[4];
    int32_t rc = aim_wfx_4c_density_get_state_identity(density, &state);
    CHECK(rc == AIM_OK && state.identity_record_present && state.state_id == 0 && state.selected &&
          state.wfx_state == record->selected_wfx_state &&
          state.solved && state.converged && state.has_energy && !state.has_native_root &&
          strcmp(state.producer, "ChronusQ") == 0 && strcmp(state.method, "4C-HF") == 0 &&
          strcmp(state.spin_sector, "four_component_spinor") == 0 &&
          strcmp(record->density_kind, "SCF") == 0 && record->native_status == 1 &&
          record->native_state_matches == 1 && fabs(state.energy_hartree - record->native_host_total) < 1e-11,
          "selected native HeH+ SCF state and field manifest");
    rc = aim_4c_mol_ref_energy_native(ctx, density, &total);
    if (rc == AIM_OK) rc = aim_4c_mol_ref_native_terms(ctx, density, terms);
    CHECK(rc == AIM_OK && fabs(total - record->native_host_total) < 1e-8 &&
          fabs(total - record->reference_E_dcb) < 1e-10, "full native DCB reference (%d)", rc);
    if (rc != AIM_OK) return;
    for (int k = 0; k < 4; ++k)
        CHECK(fabs(terms[k] - record->native_aim_terms[k]) < 1e-10 &&
              fabs(terms[k] - record->native_host_terms[k]) < 1e-8,
              "independent native operator term %d", k);
    printf("native_HeHplus total=%.17g host=%.17g field=%.17g\n",
           total, record->native_host_total, record->field_E_dcb);
}

/* The independent molecular contractions require no second basin integration. */
static void check_references(aim_ctx *ctx, const aim_wfx_4c_density *density,
                             const aim_h5_4c_field_record *record, const chain *model)
{
    double n, t, vne, dipole[3], dc, dcg, dcb;
    int32_t rc = aim_4c_mol_ref_1e(ctx, density, &n, &t, &vne, dipole);
    if (rc == AIM_OK) rc = aim_4c_mol_ref_energy(ctx, density, AIM_4C_BIE_COULOMB, &dc);
    if (rc == AIM_OK) rc = aim_4c_mol_ref_energy(ctx, density, AIM_4C_BIE_GAUNT, &dcg);
    if (rc == AIM_OK) rc = aim_4c_mol_ref_energy(ctx, density, AIM_4C_BIE_BREIT, &dcb);
    CHECK(rc == AIM_OK, "independent spinor molecular references (%d)", rc);
    if (rc != AIM_OK) return;
    CHECK(fabs(n - record->reference_N) < 1e-10 && fabs(t - record->reference_T_dirac) < 1e-10 &&
          fabs(vne - record->reference_V_ne) < 1e-10 && fabs(dc - record->reference_E_coulomb) < 1e-10 &&
          fabs(dcg - record->reference_E_dcg) < 1e-10 && fabs(dcb - record->reference_E_dcb) < 1e-10,
          "direct N, signed T, Vne, DC, DCG and DCB agree with stored references");
    for (int j = 0; j < 3; ++j)
        CHECK(fabs(dipole[j] - record->reference_dipole[j]) < 1e-10, "molecular dipole[%d]", j);
    const double coulomb = dc - t - vne - record->reference_V_nn;
    const double expected[AIM_H5_4C_FIELD_VALUE_COUNT] = {
        n, t, vne, vne, coulomb, coulomb, dcg - dc, dcg - dc, dcb - dcg, dcb - dcg, dcb - dc, dcb - dc
    };
    for (int k = 0; k < AIM_H5_4C_FIELD_VALUE_COUNT; ++k)
        CHECK(isfinite(record->error[k]) && record->error[k] >= 0.0 &&
              fabs(record->value[k] - expected[k]) <= 5e-8 + record->error[k],
              "raw field channel %d closes to the independently contracted operator", k);
    if (model) {
        double exact_t, exact_vne, exact_dipole[3];
        const double exact = held_reference(model, &exact_t, &exact_vne, exact_dipole);
        CHECK(fabs(t - exact_t) < 1e-11 && fabs(vne - exact_vne) < 1e-11 &&
              fabs(dc - exact) < 1e-11 && fabs(dcg - exact) < 1e-11 && fabs(dcb - exact) < 1e-11,
              "held analytic T, Vne and DC/DCG/DCB");
        for (int j = 0; j < 3; ++j)
            CHECK(fabs(dipole[j] - exact_dipole[j]) < 1e-11, "held analytic dipole[%d]", j);
        for (int k = AIM_H5_4C_FIELD_C_ENDPOINT; k < AIM_H5_4C_FIELD_VALUE_COUNT; ++k)
            CHECK(record->value[k] == 0.0, "one-electron pair channel %d vanishes", k);
    } else {
        check_native(ctx, density, record);
    }
    printf("N=%.17g T_signed=%.17g Vne=%.17g DC=%.17g DCG=%.17g DCB=%.17g\n", n, t, vne, dc, dcg, dcb);
}

/* Both cases hold the second, positive point nucleus in the first basin.
 * Never modify the WFX or the HDF5 path supplied by read-existing. */
static void check_project(aim_ctx *ctx, const char *path, const aim_wfx_4c_density *density, const chain *model)
{
    aim_density_source source;
    int32_t n_charges = 0;
    const double *charges = NULL;
    int32_t rc = aim_wfx_4c_density_as_source(density, &source);
    if (rc == AIM_OK) rc = aim_wfx_4c_density_get_real_nuclear_charges(density, &n_charges, &charges);
    CHECK(rc == AIM_OK && n_charges == 2 && source.n_centers == 2 && source.center_xyz && charges &&
          charges[0] == (model ? 1.0 : 2.0) && charges[1] == (model ? 2.0 : 1.0),
          "held geometry and both real nuclear charges (%d)", rc);
    if (failed) return;
    const double *xyz = source.center_xyz;
    const double electrons = model ? 1.0 : 2.0;
    aim_h5_4c_field_record record;
    rc = aim_h5_read_4c_field_record(path, &record);
    CHECK(rc == AIM_OK && record.n_regions == 2 && record.dipole_integrated == 1 &&
          record.selected_wfx_state == 1 && record.density_kind[0] &&
          fabs(record.electron_count - electrons) < 1e-12 && fabs(record.rdm_trace - electrons) < 1e-12 &&
          record.operator_flag == AIM_4C_BIE_BREIT && strcmp(record.kinetic, "signed_rest_subtracted_Dirac") == 0 &&
          strcmp(record.selector_effective_id, "J0_space") == 0 &&
          strcmp(record.selector_representation_id, "dirac_4c") == 0 &&
          record.error_estimate_certified == 0 && record.closure_verified == 1 &&
          strcmp(record.method, "adaptive_vector_ray_v2") == 0 &&
          strcmp(record.regional_K2_status, "open") == 0 && strcmp(record.J0_selector_M1_status, "open") == 0,
          "adaptive DCB field with signed kinetic energy and open marks (%d)", rc);
    if (rc != AIM_OK) return;
    if (model) {
        CHECK(record.native_status == 0 && record.native_state_matches == -1 && isnan(record.native_host_total) &&
              isnan(record.native_host_terms[0]) && isnan(record.native_aim_terms[0]) &&
              isnan(record.native_host_minus_aim[0]), "one-electron case has no native manifest");
    }
    check_references(ctx, density, &record, model);
    CHECK(record.region[0].atom_index == -1 && record.region[1].atom_index == -1 &&
          isnan(record.region[0].value[AIM_H5_4C_FIELD_N]) &&
          isnan(record.region[1].value[AIM_H5_4C_FIELD_N]) &&
          isnan(record.region[0].E_BIE) && isnan(record.region[1].E_BIE),
          "dynamic records leave both legacy inline regions unmistakably unavailable");

    int32_t n_regions = 0;
    CHECK(aim_h5_read_4c_field_regions(path, 0, NULL, &n_regions) == AIM_OK && n_regions == 2,
          "capacity query reports both basin table rows");
    aim_h5_4c_adaptive_region regions[2];
    regions[0].basin_row_index = -777;
    CHECK(aim_h5_read_4c_field_regions(path, 1, regions, &n_regions) == AIM_ERR_RANGE &&
          n_regions == 2 && regions[0].basin_row_index == -777,
          "short capacity returns the required count without partial writes");
    rc = aim_h5_read_4c_field_regions(path, 2, regions, &n_regions);
    CHECK(rc == AIM_OK && n_regions == 2,
          "full adaptive table readback");
    if (rc != AIM_OK || n_regions != 2) return;
    const uint32_t owner_flags = AIM_H5_4C_FIELD_REGION_HAS_BASIN_ROW |
        AIM_H5_4C_FIELD_REGION_HAS_DIPOLE_ORIGIN | AIM_H5_4C_FIELD_REGION_HAS_CONVERGENCE;
    CHECK(regions[0].basin_row_index == 0 && regions[0].field.atom_index == 0 &&
          regions[0].host_basin == 0 && regions[0].active_region == 1 &&
          regions[0].convergence_status == AIM_H5_4C_FIELD_REGION_CONVERGED && regions[0].n_points > 0 &&
          (regions[0].metadata_flags & (owner_flags | AIM_H5_4C_FIELD_REGION_HAS_RADIAL_ERROR |
                                        AIM_H5_4C_FIELD_REGION_HAS_ANGULAR_ERROR)) ==
              (owner_flags | AIM_H5_4C_FIELD_REGION_HAS_RADIAL_ERROR |
               AIM_H5_4C_FIELD_REGION_HAS_ANGULAR_ERROR),
          "active region carries ownership, convergence, and both embedded estimator tables");
    CHECK(regions[1].basin_row_index == 1 && regions[1].field.atom_index == 1 &&
          regions[1].host_basin == 1 && regions[1].active_region == 0 &&
          regions[1].convergence_status == AIM_H5_4C_FIELD_REGION_INACTIVE && regions[1].n_points == 0 &&
          (regions[1].metadata_flags & owner_flags) == owner_flags,
          "held nuclear placeholder maps to its active host without integration work");
    for (int32_t k = 0; k < AIM_H5_4C_FIELD_VALUE_COUNT; ++k) {
        CHECK(isfinite(regions[0].field.value[k]) && isfinite(regions[0].field.error[k]) &&
              isfinite(regions[0].estimator_error[AIM_H5_4C_FIELD_ESTIMATE_RADIAL][k]) &&
              isfinite(regions[0].estimator_error[AIM_H5_4C_FIELD_ESTIMATE_ANGULAR][k]) &&
              fabs(regions[0].estimator_error[AIM_H5_4C_FIELD_ESTIMATE_RADIAL][k] +
                   regions[0].estimator_error[AIM_H5_4C_FIELD_ESTIMATE_ANGULAR][k] -
                   regions[0].field.error[k]) <= 1e-15,
              "radial and angular estimates are preserved for channel %d", k);
        CHECK(regions[1].field.value[k] == 0.0 && regions[1].field.error[k] == 0.0,
              "held row has zero channel %d", k);
    }
    CHECK(isnan(regions[0].estimator_error[AIM_H5_4C_FIELD_ESTIMATE_TRAJECTORY][AIM_H5_4C_FIELD_N]) &&
          isnan(regions[0].estimator_error[AIM_H5_4C_FIELD_ESTIMATE_OUTER][AIM_H5_4C_FIELD_N]) &&
          (regions[0].metadata_flags & (AIM_H5_4C_FIELD_REGION_HAS_TRAJECTORY_ERROR |
                                        AIM_H5_4C_FIELD_REGION_HAS_OUTER_ERROR)) == 0,
          "unavailable trajectory and outer estimators remain NaN and unmarked");
    for (int32_t e = 0; e < AIM_H5_4C_FIELD_ESTIMATE_COUNT; ++e)
        CHECK(isnan(regions[1].estimator_error[e][AIM_H5_4C_FIELD_N]),
              "inactive row has no fabricated estimator %d", e);

    aim_atom_result atoms[2];
    int32_t basin_count = 0, has_bie = 0;
    rc = aim_h5_read_basins(path, &basin_count, &has_bie, 2, atoms, NULL);
    CHECK(rc == AIM_OK && basin_count == 2 && has_bie == 1 &&
          atoms[0].atom_index == 0 && atoms[0].host_basin == 0 && atoms[0].N == regions[0].field.value[AIM_H5_4C_FIELD_N] &&
          atoms[0].nuclear_charge == charges[0] + charges[1] &&
          atoms[1].atom_index == 1 && atoms[1].host_basin == 1 && atoms[1].N == 0.0 &&
          atoms[1].nuclear_charge == 0.0 &&
          atoms[1].E_BIE == 0.0 && atoms[1].V_BIE == 0.0,
          "field rows preserve the held nucleus and its active host charge");
    double sum[AIM_H5_4C_FIELD_VALUE_COUNT] = {0.0};
    for (int32_t k = 0; k < AIM_H5_4C_FIELD_VALUE_COUNT; ++k)
        sum[k] = regions[0].field.value[k] + regions[1].field.value[k];
    for (int32_t k = 0; k < AIM_H5_4C_FIELD_VALUE_COUNT; ++k)
        CHECK(fabs(sum[k] - record.value[k]) <= 5e-8 + record.error[k],
              "active and inactive row channel %d sums to molecular total within its raw estimate", k);
    const double row_v = regions[0].field.value[AIM_H5_4C_FIELD_VNE_FIELD] + regions[0].field.V_nn_field +
        regions[0].field.value[AIM_H5_4C_FIELD_C_VOLUME] + regions[0].field.value[AIM_H5_4C_FIELD_B_VOLUME];
    CHECK(fabs(regions[0].field.V_BIE - row_v) < 1e-12 &&
          fabs(regions[0].field.E_BIE -
               (regions[0].field.value[AIM_H5_4C_FIELD_T_DIRAC_SIGNED] + row_v)) < 1e-12 &&
          fabs(regions[0].field.E_BIE - record.field_E_dcb) < 1e-12 && regions[1].field.E_BIE == 0.0,
          "signed regional T plus V closes with a held placeholder");
    const double distance = hypot(hypot(xyz[3] - xyz[0], xyz[4] - xyz[1]), xyz[5] - xyz[2]);
    const double reference_nn = charges[0] * charges[1] / distance;
    CHECK(fabs(record.reference_V_nn - reference_nn) < 1e-12 &&
          fabs(record.V_nn_field - reference_nn) <= 5e-8 + 8.0 * record.V_nn_error,
          "all nuclear repulsion comes from the two original charges");
    for (int j = 0; j < 2; ++j) {
        const aim_h5_4c_adaptive_region *r = &regions[j];
        for (int k = 0; k < 3; ++k)
            CHECK(fabs(r->dipole_origin[k] - xyz[3 * j + k]) < 1e-12,
                  "row %d dipole origin[%d] matches the WFX nuclear geometry", j, k);
        printf("row=%d host=%d active=%d points=%lld N=%.17g T=%.17g Vnn=%.17g E=%.17g\n",
               j, (int)r->host_basin, (int)r->active_region, (long long)r->n_points,
               r->field.value[AIM_H5_4C_FIELD_N], r->field.value[AIM_H5_4C_FIELD_T_DIRAC_SIGNED],
               r->field.V_nn_field, r->field.E_BIE);
    }
    puts("stationary 3D J0 selector M1=open signed Dirac K2=open clamped point nuclei joint=NA worldtube=NA");
}

static void exercise_synthetic(aim_ctx *ctx, const char *wfx, const aim_wfx_4c_density *density, const chain *model)
{
    char path[1024], bad_map[1024], bad_error[1024], bad_energy[1024];
    int n = snprintf(path, sizeof(path), "%s/test_4c_adaptive_held_project.aimh5", AIM_BINARY_DIR);
    CHECK(n > 0 && (size_t)n < sizeof(path), "held field project path");
    if (n <= 0 || (size_t)n >= sizeof(path)) return;
    n = snprintf(bad_map, sizeof(bad_map), "%s/test_4c_adaptive_held_map.aimh5", AIM_BINARY_DIR);
    CHECK(n > 0 && (size_t)n < sizeof(bad_map), "held map tamper path");
    if (failed) return;
    n = snprintf(bad_error, sizeof(bad_error), "%s/test_4c_adaptive_held_error.aimh5", AIM_BINARY_DIR);
    CHECK(n > 0 && (size_t)n < sizeof(bad_error), "held error tamper path");
    if (failed) return;
    n = snprintf(bad_energy, sizeof(bad_energy), "%s/test_4c_adaptive_held_energy.aimh5", AIM_BINARY_DIR);
    CHECK(n > 0 && (size_t)n < sizeof(bad_energy), "held energy tamper path");
    if (failed) return;
    (void)remove(path); (void)remove(bad_map); (void)remove(bad_error); (void)remove(bad_energy);

    int32_t rc = aim_wfx_to_h5(wfx, path);
    if (rc == AIM_OK)
        rc = aim_ctx_set_param_str(ctx, "basin.bie_partition", "auto", NULL, 0);
    int32_t n_cps = 0, n_atoms = 0;
    if (rc == AIM_OK) rc = aim_h5_run_project(ctx, path, AIM_H5_BIE_AUTO, 0, &n_cps, &n_atoms);
    CHECK(rc == AIM_OK && n_cps == 1 && n_atoms == 2,
          "automatic held one-electron adaptive project (%d, cp=%d rows=%d): %s",
          rc, (int)n_cps, (int)n_atoms, aim_last_error_detail());
    if (rc != AIM_OK) goto cleanup;

    check_project(ctx, path, density, model);
    if (failed) goto cleanup;
#ifdef AIM_CLI_BIN_PATH
    char cli_output[65536];
    const int cli_status = aim_test_4c_verify_audit(path, cli_output, sizeof(cli_output));
    CHECK(cli_status == 0 && strstr(cli_output, "field_region_mapping=passed") &&
          strstr(cli_output, "field_energy_closure=passed") &&
          strstr(cli_output, "K2=open") && strstr(cli_output, "J0_selector_M1=open") &&
          strstr(cli_output, "field_native_record=not_applicable_single_electron") &&
          strstr(cli_output, "native_terms=unresolved") && strstr(cli_output, "status=partial"),
          "CLI verifies the adaptive held row and reports only absent native terms as partial (rc=%d): %s",
          cli_status, cli_output);
    fputs(cli_output, stdout);
#endif
    aim_h5_4c_field_record record;
    aim_atom_result atoms[2];
    int32_t basin_count = 0, has_bie = 0;
    CHECK(copy_project(path, bad_map) && tamper_i32_dataset(bad_map,
          "aim/bie/punctured_maxwell_field/regions/representative_region_index", 0, 7) &&
          aim_h5_read_4c_field_record(bad_map, &record) == AIM_ERR_PARSE,
          "reject a malformed adaptive representative map");
    CHECK(copy_project(path, bad_error) && tamper_f64_dataset(bad_error,
          "aim/bie/punctured_maxwell_field/regions/radial_error", 0, -1.0) &&
          aim_h5_read_4c_field_record(bad_error, &record) == AIM_ERR_PARSE,
          "reject a negative adaptive radial estimator entry");
    const int copied_energy = copy_project(path, bad_energy);
    CHECK(copied_energy, "copy the adaptive result for basin-row energy mutation");
    if (copied_energy) {
        rc = aim_h5_read_basins(bad_energy, &basin_count, &has_bie, 2, atoms, NULL);
        CHECK(rc == AIM_OK && basin_count == 2 && has_bie == 1, "read basin rows before energy mutation");
        if (rc != AIM_OK || basin_count != 2) goto cleanup;
        atoms[0].E_BIE += 1e-4;
        CHECK(aim_h5_write_basins(bad_energy, 2, atoms, NULL, 1) == AIM_OK &&
              aim_h5_read_4c_field_record(bad_energy, &record) == AIM_ERR_PARSE,
              "reject adaptive energy that disagrees with the stored field row");
    }
cleanup:
    (void)remove(path); (void)remove(bad_map); (void)remove(bad_error); (void)remove(bad_energy);
}

int main(int argc, char **argv)
{
    const int replay = argc == 4 && strcmp(argv[1], "read-existing") == 0;
    if (argc != 1 && !replay) {
        fprintf(stderr, "usage: %s [read-existing HeHplus.wfx HeHplus.analysis.aimh5]\n", argv[0]);
        return 2;
    }

    chain model = held_model();
    const char *input = AIM_BINARY_DIR "/test_4c_adaptive_project_input.wfx";
    if (!replay && !write_chain(input, &model)) { (void)remove(input); return 1; }
    int32_t rc = AIM_OK;
    aim_wfx_4c_density *density = replay ? aim_wfx_4c_density_load_project_state(argv[2], &rc)
                                        : aim_wfx_4c_density_load_state(input, 1, "DHF", &rc);
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx && density && rc == AIM_OK, "load the selected four-component determinant (%d)", rc);
    if (!failed) {
        if (replay) check_project(ctx, argv[3], density, NULL);
        else exercise_synthetic(ctx, input, density, &model);
    }
    if (ctx) aim_ctx_destroy(ctx);
    if (density) aim_wfx_4c_density_destroy(density);
    if (!replay) (void)remove(input);
    return failed ? 1 : 0;
}
