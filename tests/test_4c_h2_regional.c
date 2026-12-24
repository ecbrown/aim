#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#  define _POSIX_C_SOURCE 200809L
#endif

/*
 * test_4c_h2_regional.c — 4c H2 field integrals in a symmetry half-space
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_4c_internal.h"
#include "aim_test_4c_field_cli.h"

#include <math.h>
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#ifndef AIM_BINARY_DIR
#define AIM_BINARY_DIR "."
#endif

enum {
    REF_N = 0,
    REF_T,
    REF_VNE_ENDPOINT,
    REF_VNE_FIELD,
    REF_C_ENDPOINT,
    REF_C_VOLUME,
    REF_G_ENDPOINT,
    REF_G_VOLUME,
    REF_R_ENDPOINT,
    REF_R_VOLUME,
    REF_B_ENDPOINT,
    REF_B_VOLUME,
    REF_NN_VOLUME,
    REF_COUNT
};

static int g_fail;

#define CHECK(cond, ...)                                                        \
    do {                                                                        \
        if (!(cond)) {                                                          \
            fprintf(stderr, "FAIL %s:%d: ", __FILE__, __LINE__);               \
            fprintf(stderr, __VA_ARGS__);                                       \
            fputc('\n', stderr);                                                \
            g_fail = 1;                                                         \
        }                                                                       \
    } while (0)

static int close_scaled(double got, double want, double abs_tol, double rel_tol)
{
    return isfinite(got) && isfinite(want) && fabs(got - want) <= abs_tol + rel_tol * fmax(fabs(got), fabs(want));
}

/* Independent half-line integral of -(z+a) rho for the synthetic determinant.
 * A normalized half carries one electron. The transverse Gaussian factor
 * cancels in the ratio. A molecular dipole alone cannot test this moment,
 * since any opposite pair of erroneous local dipoles would cancel. */
static double synthetic_axial_dipole(int anisotropic)
{
    const double beta = 3.0, a = 0.8, k = 0.15, kp = anisotropic ? 0.30 : k;
    double number = 0.0, moment = 0.0;
    for (int i = -1; i <= 1; ++i) {
        const double center = i * a, d2 = i == 0 ? a * a : 0.0;
        const double weight = i == 0 ? 2.0 * exp(-beta * d2) : 1.0;
        const double u = -center, e = exp(-beta * u * u);
        const double m0 = 0.5 * sqrt(AIM_PI / beta) * erfc(-u * sqrt(beta));
        const double m1 = -e / (2.0 * beta);
        const double m2 = (m0 - u * e) / (2.0 * beta);
        const double m3 = (2.0 * m1 - u * u * e) / (2.0 * beta);
        const double b = 1.0 + kp * kp / beta - k * k * d2;
        const double n = b * m0 + k * k * m2;
        number += weight * n;
        moment += weight * ((center + a) * n + b * m1 + k * k * m3);
    }
    return -moment / number;
}

/* The analytic molecular contractions supply independent targets. The full
 * host manifest only labels its aggregate pair term. */
static int check_references(aim_ctx *ctx, const aim_wfx_4c_density *d, int host, int anisotropic,
                             const aim_4c_allspace_field_result *field)
{
    double v[REF_COUNT], err[REF_COUNT];
    for (int i = 0; i < REF_NN_VOLUME; ++i) {
        v[i] = field->region[0].value[i];
        err[i] = field->region[0].error[i];
        CHECK(field->region[1].value[i] == v[i] && field->value[i] == 2.0 * v[i] &&
              field->error[i] == 2.0 * err[i], "symmetry multiplicity and error for channel %d", i);
    }
    v[REF_NN_VOLUME] = field->region[0].V_nn_field;
    err[REF_NN_VOLUME] = field->region[0].V_nn_error;
    double n, t, ne, dipole[3], dc, dcg, dcb;
    if (aim_4c_mol_ref_1e(ctx, d, &n, &t, &ne, dipole) != AIM_OK ||
        aim_4c_mol_ref_energy(ctx, d, AIM_4C_BIE_COULOMB, &dc) != AIM_OK ||
        aim_4c_mol_ref_energy(ctx, d, AIM_4C_BIE_GAUNT, &dcg) != AIM_OK ||
        aim_4c_mol_ref_energy(ctx, d, AIM_4C_BIE_BREIT, &dcb) != AIM_OK) return 0;
    const double *x = d->atom_xyz;
    const double distance = hypot(hypot(x[3] - x[0], x[4] - x[1]), x[5] - x[2]);
    const double zz = d->atomic_Z[0] * d->atomic_Z[1];
    const double nn = zz / distance;
    const double exact_tail = zz * (1.0 / 16.0 - distance / 512.0);
    CHECK(close_scaled(field->exterior_V_nn, exact_tail, 2e-10, 0.0),
          "exterior Vnn %.16g vs exact %.16g", field->exterior_V_nn, exact_tail);
    printf("representative r>8 Vnn_field=%.15g analytic=%.15g\n", field->exterior_V_nn, exact_tail);
    for (int k = 0; k < 3; ++k) {
        double molecular = 0.0;
        for (int i = 0; i < 2; ++i)
            molecular += field->region[i].dipole[k] - field->region[i].value[REF_N] * x[3 * i + k];
        CHECK(close_scaled(molecular, dipole[k], 5e-8, 0.0), "molecular electronic dipole %d", k);
        if (!host) {
            const double expected = synthetic_axial_dipole(anisotropic) * (x[3 + k] - x[k]) / distance;
            CHECK(close_scaled(field->region[0].dipole[k], expected, 2e-9, 0.0) &&
                  close_scaled(field->region[1].dipole[k], -expected, 2e-9, 0.0),
                  "synthetic local dipole %d vs analytic half-space moment %.15g", k, expected);
        }
    }
    const double c = dc - t - ne - nn, g = dcg - dc, r = dcb - dcg, b = dcb - dc;
    const double target[REF_COUNT] = {n, t, ne, ne, c, c, g, g, r, r, b, b, nn};
    const char *const name[REF_COUNT] = {"N", "signed_T", "Vne_electron_endpoint", "Vne_field",
                                          "C_endpoint", "C_volume", "G_endpoint", "G_volume",
                                          "R_endpoint", "R_volume", "Breit_endpoint", "Breit_volume", "Vnn_field"};
    CHECK(close_scaled(n, 2.0, 1e-8, 0.0), "normalized occupied spinors");
    for (int k = 0; k < REF_COUNT; ++k) {
        const int magnetic = k >= REF_G_ENDPOINT && k <= REF_B_VOLUME;
        const double tol = (magnetic ? 1e-10 : 2.5e-8) + 8.0 * err[k];
        printf("H2 left %s=%.15g raw_minus_half_reference=%+.3e order_delta=%.3e\n",
               name[k], v[k], v[k] - 0.5 * target[k], err[k]);
        CHECK(close_scaled(v[k], 0.5 * target[k], tol, 0.0), "regional %s vs independent half-reference", name[k]);
    }
    /* Symmetric NE source includes the reciprocal half at the own puncture. */
    const double qne = field->symmetric_V_ne;
    if (anisotropic) {
        CHECK(r < -1e-9 && v[REF_R_VOLUME] < -1e-9 &&
              fabs(v[REF_R_VOLUME]) > 100.0 * err[REF_R_VOLUME],
              "anisotropic exchange has resolved negative retardation %.15g", v[REF_R_VOLUME]);
    }
    CHECK(close_scaled(qne, v[REF_VNE_FIELD], 1e-8, 0.0), "half-electron plus half-puncture Vne vs field");
    CHECK(close_scaled(v[REF_B_VOLUME], v[REF_G_VOLUME] + v[REF_R_VOLUME], 2e-11, 2e-10),
          "direct Breit vs Gaunt plus retardation");
    const double one = v[REF_T] + v[REF_VNE_FIELD];
    const double two = v[REF_C_VOLUME] + v[REF_B_VOLUME];
    const double regional = one + two + v[REF_NN_VOLUME];
    CHECK(close_scaled(2.0 * regional, dcb, 8e-8, 0.0), "symmetry sum vs full DCB molecular reference");
    printf("representative=atom0 partner=mirror multiplicity=2 E_region=%.15g Qne=%.15g "
           "E_region_minus_half_DCB=%+.3e E_sum_minus_DCB=%+.3e\n",
           regional, qne, regional - 0.5 * dcb, 2.0 * regional - dcb);
    if (host) {
        const double totals[4] = {2.0 * one, 2.0 * two, 2.0 * v[REF_NN_VOLUME], 2.0 * regional};
        const char *const terms[4] = {"one_electron", "two_electron", "nuclear_repulsion", "total"};
        int seen[4] = {0, 0, 0, 0};
        for (int32_t i = 0; i < d->n_native_terms; ++i) {
            const char *key = d->native_term_names + (size_t)i * d->native_term_stride;
            const double value = d->native_term_values[i];
            int k = 0;
            while (k < 4 && strcmp(key, terms[k]) != 0) ++k;
            if (k == 4) {
                if (value != 0.0) return 0;
                continue;
            }
            if (seen[k]) return 0;
            seen[k] = 1;
            printf("H2 host %s=%.15g field_minus_host=%+.3e\n", key, value, totals[k] - value);
            CHECK(close_scaled(totals[k], value, 1e-7, 0.0), "integrated %s vs native aggregate", key);
        }
        for (int k = 0; k < 4; ++k) if (!seen[k]) return 0;
    }
    return 1;
}

static void compare_integrals(aim_ctx *ctx, const aim_wfx_4c_density *d, int host, int anisotropic)
{
    if (host) {
        double ref[4];
        const int complete = d->native_op_has_classes && d->native_op_classes[0] == 1 &&
            d->native_op_classes[1] == 1 && d->native_op_classes[2] == 1 && d->native_op_classes[3] == 1 &&
            strcmp(d->native_ss_model, "NONE") == 0 && aim_4c_mol_ref_native_terms(ctx, d, ref) == AIM_OK;
        CHECK(complete, "requires a state-bound full DCB operator and complete manifest");
        if (!complete) return;
    }
    printf("input=%s wfx_state=%d density_kind=%s trace=%.15g c_au=%.15g basis_L=%d basis_S=%d\n",
           host ? "ChronusQ" : anisotropic ? "anisotropic" : "synthetic", d->wfx_state,
           d->density_kind, d->rdm_trace, d->c_light, d->n_prim_l, d->n_prim_s);
    aim_sym_state *sym = NULL;
    aim_density_source src;
    const aim_cp_search_options options = {1e-14, 24.0, 6, 0};
    aim_cp cp[16];
    aim_cp_search_report report = {0};
    int32_t rc = aim_wfx_4c_density_as_source(d, &src);
    if (rc == AIM_OK) rc = aim_sym_state_build_4c(ctx, d, &sym);
    if (rc == AIM_OK && sym) {
        printf("orbital_certificate=%d operations=%d/%d\n",
               sym->certificate_kind == AIM_SYM_CERT_ORBITAL, sym->n_used, sym->n_found);
        aim_sym_state_install(ctx, sym);
        rc = aim_search_critical_points_source(ctx, &src, &options, 16, cp, &report);
    } else {
        CHECK(0, "construct first-class orbital symmetry state (%d)", rc);
        return;
    }
    CHECK(rc == AIM_OK && report.n_written == 3 && report.counts_nbrc[0] == 2 && report.counts_nbrc[1] == 1,
          "two isolated maxima and one bond saddle (%d, flags=%d)", rc, report.status_flags);
    if (rc == AIM_OK && report.n_written == 3) {
        aim_4c_allspace_field_result field;
        rc = aim_wfx_4c_bie_mirror_field(ctx, d, cp, &report, &field);
        CHECK(rc == AIM_OK, "compactified mirror quadrature (%d, CP flags=%d)", rc, report.status_flags);
        if (rc == AIM_OK) {
            printf("order=%d selector=stationary_3D_J0 M1=open kinetic=signed_rest_subtracted_Dirac "
                   "K2=open nuclear_model=clamped_point joint=not_applicable worldtube=not_applicable "
                   "sampled_plane_max_abs_grad=%.3e sampled_plane_max_abs_flux=%.3e\n",
                   field.radial_order, field.plane_max_abs_grad, field.plane_max_abs_flux);
            CHECK(field.n_regions == 2 && check_references(ctx, d, host, anisotropic, &field),
                  "independent molecular and regional reference evaluation");
            aim_cp_search_report bad = report;
            bad.n_written = 2;
            CHECK(aim_wfx_4c_bie_mirror_field(ctx, d, cp, &bad, &field) == AIM_ERR_UNSUPPORTED,
                  "refuse a truncated topology");
            aim_cp displaced[3];
            memcpy(displaced, cp, sizeof(displaced));
            for (int i = 0; i < 3; ++i)
                if (displaced[i].type == AIM_CP_BOND) displaced[i].xyz[1] += 1e-4;
            CHECK(aim_wfx_4c_bie_mirror_field(ctx, d, displaced, &report, &field) == AIM_ERR_UNSUPPORTED,
                  "refuse an off-plane or off-axis saddle with unchanged CP counts");
            aim_sym_state_clear(ctx);
            CHECK(aim_wfx_4c_bie_mirror_field(ctx, d, cp, &report, &field) == AIM_ERR_UNSUPPORTED,
                  "refuse without an installed orbital certificate");
        }
    }
    aim_sym_state_clear(ctx);
}

typedef struct synthetic_terms {
    double t, ne, nn, coulomb, gaunt;
} synthetic_terms;

static void check_synthetic_project(const char *path, const aim_h5_4c_field_record *record,
                                    const synthetic_terms *ref)
{
    const double one = ref->t + ref->ne, two = ref->coulomb + ref->gaunt;
    const double total = one + ref->nn + two;
    aim_native_energy_terms manifest = {0};
    CHECK(aim_h5_read_native_energy_terms(path, &manifest) == AIM_OK && manifest.state &&
          strcmp(manifest.state, "SYNTHETIC_TEST") == 0 && manifest.identity &&
          strcmp(manifest.identity, "analytic Gaussian test expectation") == 0,
          "preserve the synthetic fixture identity in the project");
    aim_native_energy_terms_free(&manifest);
    CHECK(close_scaled(record->native_host_terms[0], one, 1e-13, 0.0) &&
          close_scaled(record->native_host_terms[1], ref->nn, 1e-13, 0.0) &&
          close_scaled(record->native_host_terms[2], two, 1e-13, 0.0) &&
          close_scaled(record->native_host_total, total, 1e-13, 0.0),
          "preserve the test-authored Gaussian manifest");
    for (int i = 0; i < 2; ++i) {
        const aim_h5_4c_field_region *row = &record->region[i];
        CHECK(row->atom_index == i &&
              close_scaled(row->value[REF_T], 0.5 * ref->t, 2.5e-8, 0.0) &&
              close_scaled(row->value[REF_VNE_FIELD], 0.5 * ref->ne, 2.5e-8, 0.0) &&
              close_scaled(row->V_nn_field, 0.5 * ref->nn, 2.5e-8, 0.0) &&
              close_scaled(row->value[REF_C_VOLUME], 0.5 * ref->coulomb, 2.5e-8, 0.0) &&
              close_scaled(row->value[REF_G_VOLUME], 0.5 * ref->gaunt, 1e-10, 0.0) &&
              close_scaled(row->value[REF_R_VOLUME], 0.0, 1e-10, 0.0) &&
              close_scaled(row->E_BIE, 0.5 * total, 4e-8, 0.0),
              "region %d vs closed-form Gaussian determinant", i);
    }
    char output[65536];
    const int status = aim_test_4c_verify_audit(path, output, sizeof(output));
    CHECK(status == 0 && strstr(output, "field_geometry=passed") &&
          strstr(output, "field_region_mapping=passed") && strstr(output, "dipole_reference=passed") &&
          strstr(output, "field_region0_E_closure=passed") && strstr(output, "field_region1_E_closure=passed") &&
          strstr(output, "field_energy_closure=passed") && strstr(output, "two_regions=yes") &&
          strstr(output, "field_native_record=matched") && strstr(output, "native_terms=passed") &&
          strstr(output, " status=passed"),
          "CLI checks both regions and the synthetic manifest (rc=%d): %s", status, output);
}

/* Work only on a new copy. No production field project may bypass the native
 * operator gate, even when the internal quadrature accepts an analytic fixture. */
static void check_project(aim_ctx *ctx, const char *wfx, int has_manifest, const synthetic_terms *ref)
{
    if (!aim_has_hdf5()) return;
    char path[1024];
    const int n = snprintf(path, sizeof(path), "%s/test_4c_h2_project.aimh5", AIM_BINARY_DIR);
    if (n < 0 || (size_t)n >= sizeof(path)) { CHECK(0, "test project path"); return; }
    (void)remove(path);
    int32_t rc = aim_wfx_to_h5(wfx, path);
    if (rc == AIM_OK)
        rc = aim_ctx_set_param_str(ctx, "basin.bie_partition", AIM_BIE_PARTITION_PUNCTURED_MAXWELL_FIELD, NULL, 0);
    CHECK(rc == AIM_OK, "import and select two-centre field project (%d)", rc);
    int32_t n_cps = 0, n_atoms = 0;
    if (rc == AIM_OK) {
        rc = aim_h5_run_project(ctx, path, 1, 0, &n_cps, &n_atoms);
        if (!has_manifest) {
            char code[128], reason[256];
            CHECK(rc == AIM_ERR_UNSUPPORTED &&
                  aim_h5_read_project_refusal(path, code, sizeof(code), reason, sizeof(reason), NULL) == AIM_OK &&
                  strcmp(code, "field_dcb_operator_not_state_bound") == 0,
                  "synthetic project must refuse missing native DCB metadata (%d)", rc);
        } else {
            CHECK(rc == AIM_OK && n_atoms == 2 && n_cps == 3, "state-bound mirror field project (%d): %s",
                  rc, aim_last_error_detail());
        }
    }
    if (has_manifest && rc == AIM_OK) {
        aim_h5_4c_field_record record;
        rc = aim_h5_read_4c_field_record(path, &record);
        CHECK(rc == AIM_OK && record.n_regions == 2 && record.dipole_integrated == 1 &&
              record.native_status == 1 && record.native_state_matches == 1 &&
              strcmp(record.method, "compactified_mirror_halfspace_gauss_v1") == 0 &&
              strcmp(record.regional_K2_status, "open") == 0 && strcmp(record.J0_selector_M1_status, "open") == 0 &&
              record.operator_flag == AIM_4C_BIE_BREIT, "read back named regional DCB record (%d)", rc);
        if (rc == AIM_OK) {
            int32_t region_count = 0;
            aim_h5_4c_adaptive_region regions[2];
            CHECK(aim_h5_read_4c_field_regions(path, 0, NULL, &region_count) == AIM_OK && region_count == 2,
                  "query the fixed mirror region table through the dynamic accessor");
            regions[0].basin_row_index = -777;
            CHECK(aim_h5_read_4c_field_regions(path, 1, regions, &region_count) == AIM_ERR_RANGE &&
                  region_count == 2 && regions[0].basin_row_index == -777,
                  "short dynamic region capacity reports the required count without writing");
            CHECK(aim_h5_read_4c_field_regions(path, 2, regions, &region_count) == AIM_OK &&
                  region_count == 2 && regions[0].basin_row_index == 0 &&
                  regions[1].basin_row_index == 1 && regions[0].field.atom_index == 0 &&
                  regions[1].field.atom_index == 1 &&
                  (regions[0].metadata_flags & AIM_H5_4C_FIELD_REGION_HAS_BASIN_ROW) != 0 &&
                  (regions[0].metadata_flags & AIM_H5_4C_FIELD_REGION_HAS_RADIAL_ERROR) == 0 &&
                  isnan(regions[0].estimator_error[AIM_H5_4C_FIELD_ESTIMATE_RADIAL][AIM_H5_4C_FIELD_N]),
                  "legacy mirror rows keep unavailable estimator metadata explicit");
            if (ref) check_synthetic_project(path, &record, ref);
            CHECK(close_scaled(record.region[0].E_BIE + record.region[1].E_BIE, record.reference_E_dcb, 8e-8, 0.0) &&
                  close_scaled(record.field_E_dcb, record.native_host_total, 1e-7, 0.0) &&
                  close_scaled(record.V_nn_field, record.native_host_terms[1], 1e-7, 0.0),
                  "stored regional sum and nuclear cross field");
            aim_atom_result rows[2];
            int32_t has_bie = 0;
            rc = aim_h5_read_basins(path, &n_atoms, &has_bie, 2, rows, NULL);
            CHECK(rc == AIM_OK && has_bie && n_atoms == 2, "stored generic basin rows");
            if (rc == AIM_OK && n_atoms == 2) {
                rows[0].E_BIE += 1e-4;
                rows[1].E_BIE -= 1e-4;
                CHECK(aim_h5_write_basins(path, 2, rows, NULL, 1) == AIM_OK &&
                      aim_h5_read_4c_field_record(path, &record) != AIM_OK,
                      "reject a cancelling alteration of the basin energies");
            }
        }
    }
    (void)aim_ctx_set_param_str(ctx, "basin.bie_partition", "auto", NULL, 0);
    (void)remove(path);
}

/* Offset the two native electronic aggregates in opposite directions. The
 * manifest identity and state energy still hold. Never write the source. */
static void check_manifest_refusal(aim_ctx *ctx, const char *source)
{
    if (!aim_has_hdf5()) return;
    const char *copy = AIM_BINARY_DIR "/test_4c_h2_shifted.wfx";
    const char *project = AIM_BINARY_DIR "/test_4c_h2_shifted.aimh5";
    FILE *in = fopen(source, "rb");
    FILE *out = in ? fopen(copy, "wbx") : NULL;
    CHECK(in && out, "open scratch copy of the manifest");
    if (!out) { if (in) fclose(in); return; }
    int inside = 0, changed = 0, ok = 1;
    char line[4096];
    while (ok && fgets(line, sizeof(line), in)) {
        if (strstr(line, "<AIM Native Energy Terms>")) inside = 1;
        if (strstr(line, "</AIM Native Energy Terms>")) inside = 0;
        char name[64];
        double value;
        if (inside && sscanf(line, "%63s %lf", name, &value) == 2 &&
            (!strcmp(name, "one_electron") || !strcmp(name, "two_electron"))) {
            const double shift = !strcmp(name, "one_electron") ? 1e-4 : -1e-4;
            ok = fprintf(out, " %s %.17g\n", name, value + shift) > 0;
            ++changed;
        } else {
            ok = fputs(line, out) >= 0;
        }
    }
    if (ferror(in)) ok = 0;
    if (fclose(in)) ok = 0;
    if (fclose(out)) ok = 0;
    (void)remove(project);
    int32_t rc = ok && changed == 2 ? aim_wfx_to_h5(copy, project) : AIM_ERR_IO;
    if (rc == AIM_OK)
        rc = aim_ctx_set_param_str(ctx, "basin.bie_partition", AIM_BIE_PARTITION_PUNCTURED_MAXWELL_FIELD, NULL, 0);
    int32_t n_cps = 0, n_atoms = 0;
    if (rc == AIM_OK) rc = aim_h5_run_project(ctx, project, 1, 0, &n_cps, &n_atoms);
    char code[128] = {0}, reason[256] = {0};
    CHECK(rc == AIM_ERR_UNSUPPORTED &&
          aim_h5_read_project_refusal(project, code, sizeof(code), reason, sizeof(reason), NULL) == AIM_OK &&
          !strcmp(code, "field_native_terms_mismatch"),
          "refuse opposing manifest shifts with unchanged total (%d, %s)", rc, code);
    (void)aim_ctx_set_param_str(ctx, "basin.bie_partition", "auto", NULL, 0);
    (void)remove(project);
    (void)remove(copy);
}

/* Independent analytic reference for the balanced determinant below.
 * G_b is the normalized 3D Gaussian, Phi_b its Coulomb potential.
 * Delta Phi_b = -4 pi G_b, Delta G_b = (4 b^2 r^2 - 6 b) G_b. */
static double gaussian(double b, double r)
{
    return pow(b / AIM_PI, 1.5) * exp(-b * r * r);
}

static double potential(double b, double r)
{
    return r == 0.0 ? 2.0 * sqrt(b / AIM_PI) : erf(sqrt(b) * r) / r;
}

static synthetic_terms balanced_terms(double alpha, double a, double c)
{
    /* Write L^2 as sum_i w_i G_b(x-P_i). The squared norm of each
     * spinor is f = sum_i w_i (A_i + B Delta) G_b(x-P_i).
     * The 2x2 charge matrix is -f I, so the Coulomb energy is J[f,f].
     * The small spinor is sigma.p L/(2c) and gives T = 4 c^2 int |m|^2
     * after subtracting the rest term and summing the occupied pair. */
    const double b = 2.0 * alpha, k = alpha / c, B = k * k / (4.0 * b * b);
    const double center[3] = {-a, 0.0, a};
    double w[3] = {1.0, 2.0 * exp(-b * a * a), 1.0};
    double A[3], norm = 0.0;
    for (int i = 0; i < 3; ++i) {
        A[i] = 1.0 + k * k * (1.5 / b - (i == 1 ? a * a : 0.0));
        norm += w[i] * A[i];
    }
    for (int i = 0; i < 3; ++i) w[i] /= norm;
    synthetic_terms t = {0};
    t.nn = 1.0 / (2.0 * a);
    for (int i = 0; i < 3; ++i) {
        t.t += 4.0 * c * c * w[i] * (A[i] - 1.0);
        for (int side = -1; side <= 1; side += 2) {
            const double r = fabs(center[i] - side * a);
            t.ne -= 2.0 * w[i] * (A[i] * potential(b, r) - 4.0 * AIM_PI * B * gaussian(b, r));
        }
        for (int j = 0; j < 3; ++j) {
            const double g = 0.5 * b, r = fabs(center[i] - center[j]), overlap = gaussian(g, r);
            t.coulomb += w[i] * w[j] * (A[i] * A[j] * potential(g, r) - 4.0 * AIM_PI * overlap *
                (B * (A[i] + A[j]) + B * B * (4.0 * g * g * r * r - 6.0 * g)));
            /* The traceless currents are 2 L (m x sigma). With
             * L m = -k grad(L^2)/(2b) they are solenoidal, hence R=0.
             * The Pauli trace gives G=8 J[Lm,Lm]. Integration by parts
             * gives 8 pi k^2/b^2 int L^4 with no field quadrature. */
            t.gaunt += 8.0 * AIM_PI * k * k / (b * b) * w[i] * w[j] * overlap;
        }
    }
    return t;
}

/* A test-authored manifest for an exactly specified two-spinor space.
 * Both spinors are occupied, so the determinant space is one-dimensional.
 * Solved/converged refer to this finite test model. DHF is the loader's
 * primary-spinor density label. No external calculation is asserted. */
static int write_synthetic_manifest(FILE *fp, const synthetic_terms *t, double c,
                                    const char *producer, const char *method, const char *state_label)
{
    const double one = t->t + t->ne, two = t->coulomb + t->gaunt, total = one + t->nn + two;
    return fprintf(fp,
        "<Title>\nSynthetic Gaussian determinant for the two-region field test\n</Title>\n"
        "<Model>\nSynthetic 4C-DCB Gaussian determinant\n</Model>\n"
        "<Energy = T + Vne + Vee + Vnn>\n%.17g\n</Energy = T + Vne + Vee + Vnn>\n"
        "<AIM Native Energy Terms>\n STATE SYNTHETIC_TEST\n IDENTITY analytic Gaussian test expectation\n"
        " total %.17g\n one_electron %.17g\n nuclear_repulsion %.17g\n two_electron %.17g\n"
        "</AIM Native Energy Terms>\n"
        "<AIM RDM State Catalog>\n<AIM State Identity Record>\n"
        "<AIM State ID>\n1\n</AIM State ID>\n<AIM Has Native Root>\n0\n</AIM Has Native Root>\n"
        "<AIM State Symmetry>\nDinfh\n</AIM State Symmetry>\n"
        "<AIM State Spin Sector>\nKRAMERS\n</AIM State Spin Sector>\n"
        "<AIM Has State Multiplicity>\n0\n</AIM Has State Multiplicity>\n"
        "<AIM Has State Spin Projection>\n0\n</AIM Has State Spin Projection>\n"
        "<AIM Has State Energy>\n1\n</AIM Has State Energy>\n"
        "<AIM State Energy Hartree>\n%.17g\n</AIM State Energy Hartree>\n"
        "<AIM Has Ensemble ID>\n0\n</AIM Has Ensemble ID>\n"
        "<AIM Has Ensemble Member>\n0\n</AIM Has Ensemble Member>\n"
        "<AIM Has Ensemble Weight>\n0\n</AIM Has Ensemble Weight>\n"
        "<AIM State Solved>\n1\n</AIM State Solved>\n<AIM State Converged>\n1\n</AIM State Converged>\n"
        "<AIM State Selected>\n1\n</AIM State Selected>\n<AIM Producer>\n%s\n</AIM Producer>\n"
        "<AIM Method>\n%s\n</AIM Method>\n<AIM State Label>\n%s\n</AIM State Label>\n"
        "<AIM RDM Block Link>\n<AIM RDM Record ID>\n-1\n</AIM RDM Record ID>\n"
        "<AIM RDM Rank>\n1\n</AIM RDM Rank>\n<AIM WFX State Ordinal>\n1\n</AIM WFX State Ordinal>\n"
        "<AIM Density Kind>\nPRIMARY_ORBITALS\n</AIM Density Kind>\n"
        "<AIM RDM Storage>\nPRIMARY_ORBITALS\n</AIM RDM Storage>\n</AIM RDM Block Link>\n"
        "</AIM State Identity Record>\n</AIM RDM State Catalog>\n"
        "<AIM Native 4C Operator Metadata>\n"
        "VERSION 1\nOPERATOR 4C-DCB\nKERNEL AIM_4C_BREIT_INSTANTANEOUS_V1\n"
        "FREQUENCY_MODEL INSTANTANEOUS\nSIGN_CONVENTION AIM_4C_BIE_V1\nTREATMENT VARIATIONAL\n"
        "TERM_SOURCE AIM_NATIVE_ENERGY_TERMS\nWFX_STATE 1\nSTATE_ID 1\nDENSITY_KIND DHF\n"
        "MANIFEST_STATE SYNTHETIC_TEST\nNATIVE_ROOT NA\nROOT_INDEX_BASE NA\n"
        "METHOD %s\nSYMMETRY Dinfh\nSPIN_SECTOR KRAMERS\n"
        "STATE_ENERGY_HARTREE %.17g\nC_AU %.17g\nSCALE 1\n"
        "GAUNT_CURRENT_SCOPE FULL_4C\nRETARDATION_CURRENT_SCOPE FULL_4C\n"
        "GAUNT_INCLUDED 1\nRETARDATION_INCLUDED 1\nOPERATOR_MATCH EXACT\nCOMPLETE 1\n"
        "</AIM Native 4C Operator Metadata>\n"
        "<AIM Two-Electron Integral Classes>\n1 1 1 1\n</AIM Two-Electron Integral Classes>\n"
        "<AIM Small-Small Model>\nNONE\n</AIM Small-Small Model>\n",
        total, total, one, t->nn, two, total, producer, method, state_label, method, total, c) > 0;
}

/* L is the normalized bonding s sum. The small block is i sigma.m, with
 * m_j = -k_j d_j L/(2 alpha). In bond coordinates D=z-a*tanh(2 alpha a z),
 * rho=2 L^2 (1+k_perp^2 s^2+k_parallel^2 D^2). Both k_j^2 < 2 alpha, D' <= 1
 * and 2 alpha a^2 > 1 give two maxima and a midpoint saddle. With unequal k,
 * curl(L m) is nonzero, so the traceless current divergence produces negative
 * retardation through exchange. This second synthetic control also reverses
 * and rotates the bond, translates the midpoint and uses equal charges Z=2. */
static int write_h2_with_state_metadata(const char *path, int anisotropic, synthetic_terms *manifest,
                                        const char *producer, const char *method, const char *state_label)
{
    if (anisotropic && manifest) return 0;
    const double alpha = 1.5, a = 0.8, c = 10.0, k = alpha / c;
    const double kp = anisotropic ? 2.0 * k : k;
    const double kx = k, ky = kp, kz = anisotropic ? kp : k;
    const double z = anisotropic ? 2.0 : 1.0;
    const double offset = anisotropic ? 0.25 : 0.0;
    const double overlap = exp(-2.0 * alpha * a * a);
    const double s0 = pow(AIM_PI / (2.0 * alpha), 1.5);
    const double norm = 1.0 / sqrt(2.0 * s0 * ((1.0 + overlap) * (1.0 + (2.0 * kp * kp + k * k) / (4.0 * alpha)) -
                                           k * k * a * a * overlap));
    FILE *fp = fopen(path, "wb");
    if (!fp) return 0;
    int ok = 1;
    if (manifest) {
        *manifest = balanced_terms(alpha, a, c);
        ok = write_synthetic_manifest(fp, manifest, c, producer, method, state_label);
    }
    if (ok) ok = fprintf(fp,
        "<Number of Nuclei>\n2\n</Number of Nuclei>\n"
        "<Number of Primitives>\n2\n</Number of Primitives>\n"
        "<Number of Electrons>\n2\n</Number of Electrons>\n"
        "<Nuclear Charges>\n%.17g %.17g\n</Nuclear Charges>\n"
        "<Nuclear Charge Distribution>\nPOINT\n</Nuclear Charge Distribution>\n"
        "<Nuclear Cartesian Coordinates>\n%.17g %.17g %.17g\n%.17g %.17g %.17g\n</Nuclear Cartesian Coordinates>\n"
        "<Primitive Centers>\n1 2\n</Primitive Centers>\n"
        "<Primitive Types>\n1 1\n</Primitive Types>\n"
        "<Primitive Exponents>\n%.17g %.17g\n</Primitive Exponents>\n"
        "<Relativistic 4c and X2C Spinor Blocks>\n"
        "<Relativistic Hamiltonian>\n4C-DCB\n</Relativistic Hamiltonian>\n"
        "<Speed of Light au>\n%.17g\n</Speed of Light au>\n"
        "<Small Component Primitive Count>\n6\n</Small Component Primitive Count>\n"
        "</Relativistic 4c and X2C Spinor Blocks>\n"
        "<Small Component Primitive Centers>\n1 1 1 2 2 2\n</Small Component Primitive Centers>\n"
        "<Small Component Primitive Types>\n2 3 4 2 3 4\n</Small Component Primitive Types>\n"
        "<Small Component Primitive Exponents>\n%.17g %.17g %.17g %.17g %.17g %.17g\n"
        "</Small Component Primitive Exponents>\n"
        "<Kramers Spinor Count>\n2\n</Kramers Spinor Count>\n"
        "<Quaternion Kramers Spinor Basis>\n",
        z, z, anisotropic ? a : 0.0, offset, anisotropic ? 0.0 : -a,
        anisotropic ? -a : 0.0, offset, anisotropic ? 0.0 : a,
        alpha, alpha, c, alpha, alpha, alpha, alpha, alpha, alpha) > 0;
    for (int spin = 0; spin < 2 && ok; ++spin) {
        const double up = spin == 0 ? norm : 0.0, down = spin == 1 ? norm : 0.0;
        ok = fprintf(fp,
            "<Spinor Number>\n%d\n</Spinor Number>\n 1 %d -0.5 1.0 -1\n"
            "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
            "%.17g 0 %.17g 0\n%.17g 0 %.17g 0\n"
            "</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
            "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n",
            spin + 1, 1 - 2 * spin, up, down, up, down) > 0;
        for (int i = 0; i < 2 && ok; ++i)
            ok = fprintf(fp, "0 %.17g 0 %.17g\n%.17g 0 %.17g 0\n0 %.17g 0 %.17g\n",
                         kx * down, kx * up, ky * down, -ky * up, kz * up, -kz * down) > 0;
        if (ok) ok = fputs("</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n", fp) >= 0;
    }
    if (ok) ok = fputs("</Quaternion Kramers Spinor Basis>\n", fp) >= 0;
    return fclose(fp) == 0 && ok;
}

static int write_h2(const char *path, int anisotropic, synthetic_terms *manifest)
{
    return write_h2_with_state_metadata(path, anisotropic, manifest,
                                        "synthetic_test_fixture", "TEST_GAUSSIAN", "synthetic 4C state");
}

static int append_wfx_text(const char *path, const char *text)
{
    if (!path || !text) return 0;
    FILE *fp = fopen(path, "ab");
    if (!fp) return 0;
    const size_t n = strlen(text);
    const int ok = fwrite(text, 1u, n, fp) == n;
    return fclose(fp) == 0 && ok;
}

static int wrap_current_wfx_as_zero_time_frame(const char *path)
{
    FILE *fp = fopen(path, "rb");
    if (!fp || fseek(fp, 0L, SEEK_END) != 0) {
        if (fp) (void)fclose(fp);
        return 0;
    }
    const long end = ftell(fp);
    if (end < 0L || (uintmax_t)end > (uintmax_t)(SIZE_MAX - 1u) || fseek(fp, 0L, SEEK_SET) != 0) {
        (void)fclose(fp);
        return 0;
    }
    const size_t n = (size_t)end;
    char *contents = (char *)malloc(n + 1u);
    if (!contents) {
        (void)fclose(fp);
        return 0;
    }
    const int read_ok = fread(contents, 1u, n, fp) == n;
    const int close_ok = fclose(fp) == 0;
    if (!read_ok || !close_ok) {
        free(contents);
        return 0;
    }
    contents[n] = '\0';

    fp = fopen(path, "wb");
    if (!fp) {
        free(contents);
        return 0;
    }
    int ok = fputs("<Number of Frames>\n1\n</Number of Frames>\n"
                   "<Time-Dependent Wavefunction Frames>\n<Frame>\n", fp) >= 0;
    if (ok) ok = fwrite(contents, 1u, n, fp) == n;
    if (ok) ok = fputs("\n<AIM Full Frame>\n1\n</AIM Full Frame>\n"
                       "<Time Step Index>\n0\n</Time Step Index>\n"
                       "<Time>\n0\n</Time>\n</Frame>\n"
                       "</Time-Dependent Wavefunction Frames>\n", fp) >= 0;
    free(contents);
    return fclose(fp) == 0 && ok;
}

/* values[] is laid out as v[] of check_references: the AIM_4C_ALLSPACE_N_VALUES (12) channels that aim_4c_field_point
 * writes, then in the last of the REF_COUNT (13) slots the nuclear-nuclear volume that it returns apart. Every slot is
 * set on success, so that two evaluations compare byte for byte with memcmp; the last slot used to be left as stack
 * garbage, which two evaluations share by luck on Linux and do not share on macOS. */
_Static_assert((int)REF_NN_VOLUME == (int)AIM_4C_ALLSPACE_N_VALUES,
               "aim_4c_field_point fills exactly the channels before REF_NN_VOLUME");

static int field_point_values(const aim_wfx_4c_density *density, double values[REF_COUNT], double *nn)
{
    aim_4c_field_plan plan = {0};
    aim_4c_field_workspace work = {0};
    const double xyz[3] = {0.25, 0.1, 0.4};
    int32_t rc = aim_4c_field_plan_init(&plan, density);
    if (rc == AIM_OK) rc = aim_4c_field_workspace_init(&work, &plan);
    if (rc == AIM_OK) rc = aim_4c_field_point(&plan, &work, xyz, values, nn);
    if (rc == AIM_OK) values[REF_NN_VOLUME] = *nn;
    aim_4c_field_workspace_free(&work);
    aim_4c_field_plan_free(&plan);
    return rc == AIM_OK;
}

static void check_zero_static_field_metadata(const char *path)
{
    static const char zero_field[] =
        "\n<External Electromagnetic Fields>\n0 0 0\n0 0 0\n</External Electromagnetic Fields>\n";
    static const char nonzero_field[] =
        "\n<External Electromagnetic Fields>\n0.001 0 0\n0 0 0\n</External Electromagnetic Fields>\n";
    static const char full_zero_field[] =
        "\n<External Electromagnetic Fields>\n"
        "0 0 0\n0 0 0\n0 0 0\n0 0 0\n</External Electromagnetic Fields>\n";
    static const char unrelated_title[] = "\n<Title>Archived RT-TDDFT state mentioned in a title</Title>\n";
    static const char time_dependent_model[] = "\n<Model>\nRT-TDDFT final snapshot\n</Model>\n";
    static const char zero_time[] = "\n<Time>\n0\n</Time>\n";
    static const char nonzero_time[] = "\n<Time>\n0.125\n</Time>\n";
    double base[REF_COUNT] = {0.0}, zero[REF_COUNT] = {0.0}, nn_base = NAN, nn_zero = NAN;
    char h5_path[1200];
    const int h5_path_len = snprintf(h5_path, sizeof(h5_path), "%s-zero-fields.aimh5", path);
    CHECK(h5_path_len >= 0 && (size_t)h5_path_len < sizeof(h5_path), "form the static metadata AIM-H5 path");
    int32_t status = AIM_OK;
    int base_ok = 0;

    CHECK(write_h2(path, 0, NULL), "write the unannotated 4c comparison fixture");
    aim_wfx_4c_density *d_base = aim_wfx_4c_density_load_state(path, 1, "DHF", &status);
    CHECK(d_base && status == AIM_OK, "load the unannotated 4c comparison fixture (%d)", status);
    if (d_base) {
        base_ok = field_point_values(d_base, base, &nn_base);
        CHECK(base_ok, "evaluate the unannotated static point");
    }
    aim_wfx_4c_density_destroy(d_base);

    CHECK(write_h2(path, 0, NULL) && append_wfx_text(path, unrelated_title) && append_wfx_text(path, zero_field),
          "write static zero fields with unrelated archived RT/TD title text");
    status = AIM_OK;
    aim_wfx_4c_density *d_unrelated_text = aim_wfx_4c_density_load_state(path, 1, "DHF", &status);
    CHECK(d_unrelated_text && status == AIM_OK && !d_unrelated_text->em_time_dependent_state,
          "unrelated title text does not mark the selected static state time-dependent (%d)", status);
    if (d_unrelated_text) {
        CHECK(field_point_values(d_unrelated_text, zero, &nn_zero),
              "unrelated RT/TD title text does not block a static zero-field point");
        CHECK(base_ok && memcmp(base, zero, sizeof(base)) == 0 && nn_base == nn_zero,
              "unrelated RT/TD title text leaves the static field unchanged");
    }
    aim_wfx_4c_density_destroy(d_unrelated_text);

    CHECK(write_h2(path, 0, NULL) && append_wfx_text(path, zero_field),
          "write the explicit six-zero E/B fixture");
    status = AIM_OK;
    aim_wfx_4c_density *d_zero = aim_wfx_4c_density_load_state(path, 1, "DHF", &status);
    CHECK(d_zero && status == AIM_OK && d_zero->em_has_field_frame && !d_zero->em_has_vec_potential &&
          !d_zero->em_has_gauge_origin && !d_zero->em_has_frames,
          "load the explicit static E/B metadata (%d)", status);
    if (d_zero) {
        const int zero_ok = field_point_values(d_zero, zero, &nn_zero);
        CHECK(zero_ok, "evaluate the explicit zero-field point");
        CHECK(base_ok && zero_ok && memcmp(base, zero, sizeof(base)) == 0 && nn_base == nn_zero,
              "absent and explicit six-zero static E/B metadata give identical 4c field values");
    }
    aim_wfx_4c_density_destroy(d_zero);

    CHECK(write_h2(path, 0, NULL) && append_wfx_text(path, full_zero_field),
          "write the explicit zero E/B/A/gauge fixture");
    status = AIM_OK;
    aim_wfx_4c_density *d_full_zero = aim_wfx_4c_density_load_state(path, 1, "DHF", &status);
    CHECK(d_full_zero && status == AIM_OK && d_full_zero->em_has_field_frame &&
          d_full_zero->em_has_vec_potential && d_full_zero->em_has_gauge_origin,
          "load the full all-zero static field metadata (%d)", status);
    if (d_full_zero) {
        CHECK(field_point_values(d_full_zero, zero, &nn_zero), "evaluate the full zero-field point");
        CHECK(base_ok && memcmp(base, zero, sizeof(base)) == 0 && nn_base == nn_zero,
              "all-zero E/B/A/gauge metadata gives the same field as absent metadata");
    }
    aim_wfx_4c_density_destroy(d_full_zero);

    if (aim_has_hdf5() && h5_path_len >= 0 && (size_t)h5_path_len < sizeof(h5_path)) {
        (void)remove(h5_path);
        CHECK(aim_wfx_to_h5(path, h5_path) == AIM_OK, "round-trip static zero-field WFX to AIM-H5");
        status = AIM_OK;
        aim_wfx_4c_density *d_h5 = aim_wfx_4c_density_load_state(h5_path, 1, "DHF", &status);
        CHECK(d_h5 && status == AIM_OK && d_h5->em_has_field_frame && d_h5->em_has_vec_potential &&
              d_h5->em_has_gauge_origin && d_h5->em_has_time_metadata && !d_h5->em_has_frames &&
              d_h5->em_time_au == 0.0 && d_h5->em_time_step_index == 0,
              "AIM-H5 readback retains zero static fields/time and no frame series (%d)", status);
        if (d_h5) {
            CHECK(field_point_values(d_h5, zero, &nn_zero), "evaluate the AIM-H5 zero-field point");
            CHECK(base_ok && memcmp(base, zero, sizeof(base)) == 0 && nn_base == nn_zero,
                  "AIM-H5 zero-field roundtrip preserves the static 4c field");
        }
        aim_wfx_4c_density_destroy(d_h5);
        (void)remove(h5_path);
    }

    CHECK(write_h2(path, 0, NULL) && append_wfx_text(path, nonzero_field),
          "write the nonzero static field refusal fixture");
    status = AIM_OK;
    aim_wfx_4c_density *d_nonzero = aim_wfx_4c_density_load_state(path, 1, "DHF", &status);
    CHECK(d_nonzero && status == AIM_OK, "load the nonzero field refusal fixture (%d)", status);
    if (d_nonzero) {
        aim_4c_field_plan plan = {0};
        CHECK(aim_4c_field_plan_init(&plan, d_nonzero) == AIM_ERR_UNSUPPORTED,
              "nonzero static electric field remains refused");
        aim_4c_field_plan_free(&plan);
    }
    aim_wfx_4c_density_destroy(d_nonzero);

    CHECK(write_h2(path, 0, NULL) && append_wfx_text(path, zero_field) && append_wfx_text(path, zero_time),
          "write the explicit zero-time static fixture");
    status = AIM_OK;
    aim_wfx_4c_density *d_zero_time = aim_wfx_4c_density_load_state(path, 1, "DHF", &status);
    CHECK(d_zero_time && status == AIM_OK && d_zero_time->em_has_time_metadata && d_zero_time->em_time_au == 0.0,
          "retain zero-time metadata for the static fixture (%d)", status);
    if (d_zero_time) {
        CHECK(field_point_values(d_zero_time, zero, &nn_zero),
              "zero-time metadata without a frame series remains static");
        CHECK(base_ok && memcmp(base, zero, sizeof(base)) == 0 && nn_base == nn_zero,
              "zero-time static metadata preserves the unannotated field");
    }
    aim_wfx_4c_density_destroy(d_zero_time);

    CHECK(write_h2(path, 0, NULL) && append_wfx_text(path, zero_field) && append_wfx_text(path, nonzero_time),
          "write the nonzero-time refusal fixture");
    status = AIM_OK;
    aim_wfx_4c_density *d_nonzero_time = aim_wfx_4c_density_load_state(path, 1, "DHF", &status);
    CHECK(d_nonzero_time && status == AIM_OK && d_nonzero_time->em_has_time_metadata &&
          d_nonzero_time->em_time_au != 0.0, "load nonzero-time metadata (%d)", status);
    if (d_nonzero_time) {
        aim_4c_field_plan plan = {0};
        CHECK(aim_4c_field_plan_init(&plan, d_nonzero_time) == AIM_ERR_UNSUPPORTED,
              "nonzero time remains refused");
        aim_4c_field_plan_free(&plan);
    }
    aim_wfx_4c_density_destroy(d_nonzero_time);

    CHECK(write_h2(path, 0, NULL) && append_wfx_text(path, full_zero_field) &&
          append_wfx_text(path, time_dependent_model), "write the unframed RT-TDDFT zero-field snapshot");
    status = AIM_OK;
    aim_wfx_4c_density *d_td = aim_wfx_4c_density_load_state(path, 1, "DHF", &status);
    CHECK(d_td && status == AIM_OK && d_td->em_time_dependent_state,
          "retain explicit RT/TD state provenance without a trajectory (%d)", status);
    if (d_td) {
        aim_4c_field_plan plan = {0};
        CHECK(aim_4c_field_plan_init(&plan, d_td) == AIM_ERR_UNSUPPORTED,
              "unframed explicit RT/TD source remains refused at zero fields/time");
        aim_4c_field_plan_free(&plan);
    }
    aim_wfx_4c_density_destroy(d_td);

    if (aim_has_hdf5() && h5_path_len >= 0 && (size_t)h5_path_len < sizeof(h5_path)) {
        (void)remove(h5_path);
        CHECK(aim_wfx_to_h5(path, h5_path) == AIM_OK, "round-trip unframed RT/TD WFX to AIM-H5");
        status = AIM_OK;
        aim_wfx_4c_density *d_td_h5 = aim_wfx_4c_density_load_state(h5_path, 1, "DHF", &status);
        CHECK(d_td_h5 && status == AIM_OK && d_td_h5->em_time_dependent_state && !d_td_h5->em_has_frames,
              "AIM-H5 readback retains unframed RT/TD state provenance (%d)", status);
        if (d_td_h5) {
            aim_4c_field_plan plan = {0};
            CHECK(aim_4c_field_plan_init(&plan, d_td_h5) == AIM_ERR_UNSUPPORTED,
                  "AIM-H5 explicit RT/TD source remains refused");
            aim_4c_field_plan_free(&plan);
        }
        aim_wfx_4c_density_destroy(d_td_h5);
        (void)remove(h5_path);
    }

    static const struct {
        const char *producer;
        const char *method;
        const char *state_label;
        const char *field_name;
    } selected_td_states[] = {
        {"RT-TDDFT solver", "TEST_GAUSSIAN", "selected static-name state", "producer"},
        {"synthetic_test_fixture", "RT-TDDFT", "selected static-name state", "method"},
        {"synthetic_test_fixture", "TEST_GAUSSIAN", "selected RT-TDDFT singleton", "state label"}
    };
    for (size_t i = 0; i < sizeof(selected_td_states) / sizeof(selected_td_states[0]); ++i) {
        synthetic_terms td_manifest;
        CHECK(write_h2_with_state_metadata(path, 0, &td_manifest,
              selected_td_states[i].producer, selected_td_states[i].method, selected_td_states[i].state_label) &&
              append_wfx_text(path, full_zero_field),
              "write selected typed RT-TD singleton metadata in the %s field", selected_td_states[i].field_name);
        status = AIM_OK;
        aim_wfx_4c_density *d_td_identity = aim_wfx_4c_density_load_project_state(path, &status);
        CHECK(d_td_identity && status == AIM_OK && d_td_identity->state_identity.identity_record_present &&
              d_td_identity->state_identity.density_kind == AIM_WFX_DEFAULT_ORBITALS &&
              d_td_identity->em_time_dependent_state,
              "selected state identity carries typed primary density and RT-TD %s (%d)",
              selected_td_states[i].field_name, status);
        if (d_td_identity) {
            aim_4c_field_plan plan = {0};
            CHECK(aim_4c_field_plan_init(&plan, d_td_identity) == AIM_ERR_UNSUPPORTED,
                  "selected typed RT-TD %s remains refused at zero fields/time", selected_td_states[i].field_name);
            aim_4c_field_plan_free(&plan);
        }
        aim_wfx_4c_density_destroy(d_td_identity);
    }

    CHECK(write_h2(path, 0, NULL) && append_wfx_text(path, zero_field) &&
          wrap_current_wfx_as_zero_time_frame(path), "write a full frame selected at frame/time zero");
    status = AIM_OK;
    aim_wfx_4c_density *d_frame = aim_wfx_4c_density_load_state(path, 1, "DHF", &status);
    CHECK(d_frame && status == AIM_OK && d_frame->em_has_frames && d_frame->em_frame_index == 0 &&
          d_frame->em_time_step_index == 0 && d_frame->em_time_au == 0.0,
          "preserve first-frame provenance at index/time zero (%d)", status);
    if (d_frame) {
        aim_4c_field_plan plan = {0};
        CHECK(aim_4c_field_plan_init(&plan, d_frame) == AIM_ERR_UNSUPPORTED,
              "a selected frame at index/time zero remains refused");
        aim_4c_field_plan_free(&plan);
    }
    aim_wfx_4c_density_destroy(d_frame);
    if (aim_has_hdf5() && h5_path_len >= 0 && (size_t)h5_path_len < sizeof(h5_path)) {
        (void)remove(h5_path);
        CHECK(aim_wfx_to_h5(path, h5_path) == AIM_OK, "round-trip time-dependent frame WFX to AIM-H5");
        status = AIM_OK;
        aim_wfx_4c_density *d_frame_h5 = aim_wfx_4c_density_load_state(h5_path, 1, "DHF", &status);
        CHECK(d_frame_h5 && status == AIM_OK && d_frame_h5->em_has_frames &&
              d_frame_h5->em_frame_index == 0 && d_frame_h5->em_time_au == 0.0 &&
              d_frame_h5->em_time_step_index == 0,
              "AIM-H5 roundtrip retains selected frame-zero provenance (%d)", status);
        if (d_frame_h5) {
            aim_4c_field_plan plan = {0};
            CHECK(aim_4c_field_plan_init(&plan, d_frame_h5) == AIM_ERR_UNSUPPORTED,
                  "AIM-H5 selected frame at index/time zero remains refused");
            aim_4c_field_plan_free(&plan);
        }
        aim_wfx_4c_density_destroy(d_frame_h5);
        (void)remove(h5_path);
    }
    (void)remove(path);
}

int main(void)
{
    char path[1024];
    const int n = snprintf(path, sizeof(path), "%s/test_4c_h2_regional.wfx", AIM_BINARY_DIR);
    if (n < 0 || (size_t)n >= sizeof(path)) return 1;
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    if (!ctx) return 1;
    for (int anisotropic = 0; anisotropic < 2; ++anisotropic) {
        if (!write_h2(path, anisotropic, NULL)) { CHECK(0, "write synthetic determinant"); break; }
        int32_t status = AIM_OK;
        aim_wfx_4c_density *d = aim_wfx_4c_density_load_state(path, 1, "DHF", &status);
        CHECK(d && status == AIM_OK, "load synthetic determinant (%d)", status);
        if (d) compare_integrals(ctx, d, 0, anisotropic);
        aim_wfx_4c_density_destroy(d);
        if (!anisotropic) check_project(ctx, path, 0, NULL);
        (void)remove(path);
    }
    check_zero_static_field_metadata(path);
    if (aim_has_hdf5()) {
        synthetic_terms ref;
        if (write_h2(path, 0, &ref)) {
            puts("Checking a test-authored DCB manifest for a synthetic Gaussian determinant.");
            check_project(ctx, path, 1, &ref);
            check_manifest_refusal(ctx, path);
        } else {
            CHECK(0, "write test-authored DCB determinant and catalog");
        }
        (void)remove(path);
    }
    const char *host_path = getenv("AIM_TEST_4C_H2_WFX");
    if (host_path && host_path[0]) {
        int32_t status = AIM_OK;
        aim_wfx_4c_density *d = aim_wfx_4c_density_load_project_state(host_path, &status);
        CHECK(d && status == AIM_OK, "load selected ChronusQ H2 DCB state (%d)", status);
        if (d) compare_integrals(ctx, d, 1, 0);
        aim_wfx_4c_density_destroy(d);
        check_project(ctx, host_path, 1, NULL);
        check_manifest_refusal(ctx, host_path);
    } else {
        puts("No external ChronusQ H2 state checked.");
    }
    aim_ctx_destroy(ctx);
    return g_fail ? 1 : 0;
}
