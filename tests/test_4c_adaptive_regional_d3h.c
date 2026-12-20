/*
 * test_4c_adaptive_regional_d3h.c -- adaptive regional field orbit and dipole test for a synthetic equilateral 4c state
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_4c_internal.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef AIM_BINARY_DIR
#define AIM_BINARY_DIR "."
#endif

static int failed;
#define CHECK(ok, ...) do { if (!(ok)) { \
    fprintf(stderr, "FAIL line %d: ", __LINE__); \
    fprintf(stderr, __VA_ARGS__); fputc('\n', stderr); failed = 1; \
} } while (0)

enum {
    N = AIM_4C_ALLSPACE_N,
    T = AIM_4C_ALLSPACE_T_DIRAC_SIGNED,
    NE_U = AIM_4C_ALLSPACE_VNE_FIELD,
    C_U = AIM_4C_ALLSPACE_C_VOLUME,
    G_U = AIM_4C_ALLSPACE_G_VOLUME,
    R_U = AIM_4C_ALLSPACE_R_VOLUME,
    B_U = AIM_4C_ALLSPACE_B_VOLUME,
    COUNT = AIM_4C_ALLSPACE_N_VALUES
};

static const double alpha = 0.8;
static const double side = 3.0;
static const double light_speed = 10.0;
static const double population_tolerance = 2e-5;
static const double energy_tolerance = 2e-3;

static void centers(double xyz[9])
{
    const double radius = side / sqrt(3.0);
    const double value[9] = {
        radius, 0.0, 0.0,
        -0.5 * radius, 0.5 * side, 0.0,
        -0.5 * radius, -0.5 * side, 0.0
    };
    memcpy(xyz, value, sizeof(value));
}

static int write_d3h_spinors(const char *path)
{
    double xyz[9];
    centers(xyz);
    double overlap = 0.0, kinetic = 0.0;
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            double d2 = 0.0;
            for (int k = 0; k < 3; ++k) {
                const double d = xyz[3 * i + k] - xyz[3 * j + k];
                d2 += d * d;
            }
            const double s = exp(-0.5 * alpha * d2);
            overlap += s;
            kinetic += 0.5 * alpha * (3.0 - alpha * d2) * s;
        }
    }
    const double norm = overlap + kinetic / (2.0 * light_speed * light_speed);
    const double primitive_norm = pow(2.0 * alpha / AIM_PI, 0.75);
    const double large = primitive_norm / sqrt(norm);
    const double small = alpha * large / light_speed;

    FILE *fp = fopen(path, "wb");
    if (!fp) return 0;
    fprintf(fp,
        "<Title>\nSynthetic equilateral D3h three-proton two-electron Kramers determinant; no host calculation is claimed\n</Title>\n"
        "<Keywords>\nGTO\n</Keywords>\n"
        "<Number of Nuclei>\n3\n</Number of Nuclei>\n"
        "<Number of Primitives>\n3\n</Number of Primitives>\n"
        "<Number of Electrons>\n2\n</Number of Electrons>\n"
        "<Nuclear Names>\nH1 H2 H3\n</Nuclear Names>\n"
        "<Atomic Numbers>\n1 1 1\n</Atomic Numbers>\n"
        "<Nuclear Charges>\n1.0 1.0 1.0\n</Nuclear Charges>\n"
        "<Nuclear Charge Distribution>\nPOINT\n</Nuclear Charge Distribution>\n"
        "<Nuclear Cartesian Coordinates>\n%.17g %.17g %.17g\n%.17g %.17g %.17g\n%.17g %.17g %.17g\n</Nuclear Cartesian Coordinates>\n"
        "<Primitive Centers>\n1 2 3\n</Primitive Centers>\n"
        "<Primitive Types>\n1 1 1\n</Primitive Types>\n"
        "<Primitive Exponents>\n%.17g %.17g %.17g\n</Primitive Exponents>\n"
        "<Relativistic 4c and X2C Spinor Blocks>\n"
        "<Relativistic Hamiltonian>\n4C-DCB\n</Relativistic Hamiltonian>\n"
        "<Speed of Light au>\n%.17g\n</Speed of Light au>\n"
        "<Small Component Primitive Count>\n9\n</Small Component Primitive Count>\n"
        "<Small Component Primitive Centers>\n1 1 1 2 2 2 3 3 3\n</Small Component Primitive Centers>\n"
        "<Small Component Primitive Types>\n2 3 4 2 3 4 2 3 4\n</Small Component Primitive Types>\n"
        "<Small Component Primitive Exponents>\n%.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n</Small Component Primitive Exponents>\n"
        "<Kramers Symmetry Mode>\nKR\n</Kramers Symmetry Mode>\n"
        "<Kramers Spinor Count>\n2\n</Kramers Spinor Count>\n"
        "<Kramers Pair Spinor Count>\n1\n</Kramers Pair Spinor Count>\n"
        "<Quaternion Kramers Spinor Basis>\n",
        xyz[0], xyz[1], xyz[2], xyz[3], xyz[4], xyz[5], xyz[6], xyz[7], xyz[8],
        alpha, alpha, alpha, light_speed,
        alpha, alpha, alpha, alpha, alpha, alpha, alpha, alpha, alpha);

    for (int p = 0; p < 2; ++p) {
        fprintf(fp, "<Spinor Number>\n%d\n</Spinor Number>\n", p + 1);
        fputs("<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n", fp);
        for (int i = 0; i < 3; ++i)
            fprintf(fp, "%.17g 0 %.17g 0\n", p == 0 ? large : 0.0, p == 1 ? large : 0.0);
        fputs("</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n", fp);
        fputs("<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n", fp);
        for (int i = 0; i < 3; ++i) {
            if (p == 0)
                fprintf(fp, "0 0 0 %.17g\n0 0 %.17g 0\n0 %.17g 0 0\n", small, -small, small);
            else
                fprintf(fp, "0 %.17g 0 0\n%.17g 0 0 0\n0 0 0 %.17g\n", small, small, -small);
        }
        fputs("</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n", fp);
    }
    fputs("</Quaternion Kramers Spinor Basis>\n"
          "<Kramers State Specific Spinor 1-RDMs>\n<KRDM Block>\n1 CI_UNRELAXED 2\n"
          "<Real Part>\n1.0 0.0 0.0 1.0\n</Real Part>\n"
          "<Imag Part>\n0.0 0.0 0.0 0.0\n</Imag Part>\n</KRDM Block>\n</Kramers State Specific Spinor 1-RDMs>\n"
          "</Relativistic 4c and X2C Spinor Blocks>\n<End of WFX File>\n", fp);
    const int ok = !ferror(fp);
    return fclose(fp) == 0 && ok;
}

static int closes(double got, double expected, double error)
{
    return isfinite(got) && isfinite(expected) && isfinite(error) && error >= 0.0 &&
           fabs(got - expected) <= 5e-8 + error;
}

static void verify_regional(const aim_sym_state *sym, const aim_4c_regional_field_result *result,
                            const double reference[COUNT], const double nn_reference,
                            const double dipole_reference[3], const double dc, const double dcg, const double dcb)
{
    CHECK(result->regions && result->atoms && result->errors && result->n_rows == 3 &&
          result->aggregate.n_regions == 3, "three dynamic regional rows exist");
    if (failed) return;

    int direct = -1, direct_count = 0, copy_count = 0;
    int64_t direct_points = 0, all_points = 0;
    double total_dipole[3] = {0.0, 0.0, 0.0};
    double total_dipole_error[3] = {0.0, 0.0, 0.0};
    double molecular_center[3] = {0.0, 0.0, 0.0};
    for (int a = 0; a < 3; ++a)
        for (int q = 0; q < 3; ++q) molecular_center[q] += result->atoms[a].center[q] / 3.0;

    for (int row = 0; row < 3; ++row) {
        const aim_h5_4c_adaptive_region *region = &result->regions[row];
        const aim_h5_4c_field_region *field = &region->field;
        const aim_atom_result *atom = &result->atoms[row];
        CHECK(region->basin_row_index == row && field->atom_index == row && atom->atom_index == row &&
              atom->nuclear_charge == 1.0 && region->active_region && !region->host_basin &&
              region->convergence_status == AIM_H5_4C_FIELD_REGION_CONVERGED &&
              (region->metadata_flags & (AIM_H5_4C_FIELD_REGION_HAS_BASIN_ROW |
                                         AIM_H5_4C_FIELD_REGION_HAS_DIPOLE_ORIGIN |
                                         AIM_H5_4C_FIELD_REGION_HAS_CONVERGENCE |
                                         AIM_H5_4C_FIELD_REGION_HAS_RADIAL_ERROR |
                                         AIM_H5_4C_FIELD_REGION_HAS_ANGULAR_ERROR)) ==
                  (AIM_H5_4C_FIELD_REGION_HAS_BASIN_ROW |
                   AIM_H5_4C_FIELD_REGION_HAS_DIPOLE_ORIGIN |
                   AIM_H5_4C_FIELD_REGION_HAS_CONVERGENCE |
                   AIM_H5_4C_FIELD_REGION_HAS_RADIAL_ERROR |
                   AIM_H5_4C_FIELD_REGION_HAS_ANGULAR_ERROR),
              "row %d has a converged nuclear basin owner", row);
        CHECK(atom->N == field->value[N] && atom->q == 1.0 - field->value[N] &&
              atom->E_BIE == field->E_BIE && atom->V_BIE == field->V_BIE,
              "row %d keeps the basin population and signed BIE", row);

        const int rep = region->representative_region_index;
        if (rep == row) {
            ++direct_count;
            direct = row;
            direct_points = region->n_points;
            CHECK(region->n_points > 0 && region->symmetry_operation_index == -1 &&
                  !(region->metadata_flags & AIM_H5_4C_FIELD_REGION_HAS_SYMMETRY_MAP),
                  "row %d is the only direct quadrature representative", row);
        } else {
            ++copy_count;
            CHECK(rep >= 0 && rep < 3 && region->n_points == 0 && region->symmetry_operation_index >= 0 &&
                  (region->metadata_flags & AIM_H5_4C_FIELD_REGION_HAS_SYMMETRY_MAP),
                  "row %d carries a certified D3h representative map", row);
            if (rep >= 0 && rep < 3) {
                const aim_h5_4c_field_region *source = &result->regions[rep].field;
                double mapped_center[3] = {0.0, 0.0, 0.0};
                for (int q = 0; q < 3; ++q) {
                    for (int j = 0; j < 3; ++j) {
                        mapped_center[q] += region->symmetry_R[3 * q + j] * result->atoms[rep].center[j];
                    }
                    CHECK(fabs(mapped_center[q] - atom->center[q]) < 2e-8,
                          "row %d symmetry operation maps its nuclear center component %d", row, q);
                }
                const int op_index = region->symmetry_operation_index;
                CHECK(op_index >= 0 && op_index < sym->used.n_ops,
                      "row %d symmetry map names a certified operation", row);
                if (op_index >= 0 && op_index < sym->used.n_ops)
                    CHECK(memcmp(region->symmetry_R, sym->used.ops[op_index].R, sizeof(region->symmetry_R)) == 0,
                          "row %d stores the exact certified rotation", row);
                for (int k = 0; k < COUNT; ++k)
                    CHECK(field->value[k] == source->value[k] && field->error[k] == source->error[k],
                          "row %d symmetry preserves scalar channel %d", row, k);
                for (int q = 0; q < 3; ++q) {
                    double rotated = 0.0;
                    for (int j = 0; j < 3; ++j) rotated += region->symmetry_R[3 * q + j] * source->dipole[j];
                    CHECK(fabs(field->dipole[q] - rotated) < 2e-13 &&
                          fabs(region->dipole_origin[q] - atom->center[q]) < 2e-13,
                          "row %d electronic dipole and local origin rotate with the D3h operation", row);
                }
            }
        }
        all_points += region->n_points;

        const int radial = AIM_H5_4C_FIELD_ESTIMATE_RADIAL;
        const int angular = AIM_H5_4C_FIELD_ESTIMATE_ANGULAR;
        CHECK(region->n_unconverged == result->errors[row].n_unconverged_panels &&
              region->n_points == result->errors[row].n_points,
              "row %d adaptive report preserves its point and panel counts", row);
        for (int k = 0; k < COUNT; ++k) {
            const double er = region->estimator_error[radial][k];
            const double ea = region->estimator_error[angular][k];
            const double limit = k == N ? population_tolerance / 3.0 : energy_tolerance / 15.0;
            CHECK(isfinite(er) && er >= 0.0 && isfinite(ea) && ea >= 0.0 &&
                  fabs(er + ea - field->error[k]) <= 1e-15 && field->error[k] <= limit + 1e-15,
                  "row %d channel %d retains bounded radial and angular estimates", row, k);
        }
        const double nn_radial = region->estimator_V_nn_error[radial];
        const double nn_angular = region->estimator_V_nn_error[angular];
        CHECK(isfinite(nn_radial) && nn_radial >= 0.0 && isfinite(nn_angular) && nn_angular >= 0.0 &&
              fabs(nn_radial + nn_angular - field->V_nn_error) <= 1e-15 &&
              field->V_nn_error <= energy_tolerance / 15.0 + 1e-15,
              "row %d NN channel retains bounded radial and angular estimates", row);

        const double potential = field->value[NE_U] + field->V_nn_field + field->value[C_U] + field->value[B_U];
        CHECK(fabs(field->V_BIE - potential) < 2e-12 &&
              fabs(field->E_BIE - (field->value[T] + potential)) < 2e-12 &&
              fabs(field->value[B_U] - field->value[G_U] - field->value[R_U]) < 2e-11,
              "row %d closes raw signed T, Vne, NN, C, G, R and Breit fields", row);

        for (int k = 0; k < COUNT; ++k) {
            const double expected = reference[k] / 3.0;
            CHECK(closes(field->value[k], expected, field->error[k]),
                  "row %d symmetric channel %d vs independent molecular reference (diff=%+.3e, error=%.3e)",
                  row, k, field->value[k] - expected, field->error[k]);
        }
        CHECK(closes(field->V_nn_field, nn_reference / 3.0, field->V_nn_error),
              "row %d cross-field nuclear repulsion vs the analytic equilateral point-charge value", row);

        for (int q = 0; q < 3; ++q) {
            const double displacement = atom->center[q] - molecular_center[q];
            const double er = region->estimator_dipole_error[radial][q];
            const double ea = region->estimator_dipole_error[angular][q];
            CHECK(isfinite(er) && er >= 0.0 && isfinite(ea) && ea >= 0.0 &&
                  fabs(er + ea - field->dipole_error[q]) <= 1e-15,
                  "row %d electronic dipole[%d] retains both adaptive estimates", row, q);
            total_dipole[q] += field->dipole[q] - displacement * field->value[N];
            total_dipole_error[q] += field->dipole_error[q] + fabs(displacement) * field->error[N];
            CHECK(isfinite(field->dipole[q]) && isfinite(field->dipole_error[q]) && field->dipole_error[q] >= 0.0,
                  "row %d has a finite raw electronic dipole estimate[%d]", row, q);
        }
    }
    CHECK(direct_count == 1 && copy_count == 2 && direct >= 0 && all_points == direct_points,
          "D3h integrates one representative and maps the two partner rows exactly once");
    CHECK(result->n_folded_origins == 1 && result->max_phi_fold == 4,
          "one nuclear origin uses the certified four-sector dihedral site stabilizer");

    if (direct >= 0) {
        const double *mu = result->regions[direct].field.dipole;
        const double in_plane = hypot(mu[0], mu[1]);
        CHECK(in_plane > 1e-5 && fabs(mu[2]) <= result->regions[direct].field.dipole_error[2] + 2e-8,
              "the representative has a resolved in-plane electronic dipole and D3h forbids its normal component");
    }

    for (int q = 0; q < 3; ++q)
        CHECK(closes(total_dipole[q], dipole_reference[q], total_dipole_error[q]),
              "translated regional electronic dipole[%d] closes to the independent molecular value", q);

    const aim_4c_allspace_field_result *aggregate = &result->aggregate;
    CHECK(closes(aggregate->reference_V_nn, nn_reference, 1e-13) &&
          closes(aggregate->V_nn_field, nn_reference, aggregate->V_nn_error),
          "molecular NN field closes to three independent pair repulsions");
    for (int k = 0; k < COUNT; ++k)
        CHECK(closes(aggregate->value[k], reference[k], aggregate->error[k]),
              "molecular field channel %d closes to its independent total", k);
    const double calc_dc = aggregate->value[T] + aggregate->value[NE_U] + aggregate->V_nn_field + aggregate->value[C_U];
    const double calc_dcg = calc_dc + aggregate->value[G_U];
    const double calc_dcb = calc_dc + aggregate->value[B_U];
    CHECK(closes(calc_dc, dc, aggregate->error[T] + aggregate->error[NE_U] + aggregate->V_nn_error +
                 aggregate->error[C_U]) &&
          closes(calc_dcg, dcg, aggregate->error[T] + aggregate->error[NE_U] + aggregate->V_nn_error +
                 aggregate->error[C_U] + aggregate->error[G_U]) &&
          closes(calc_dcb, dcb, aggregate->error[T] + aggregate->error[NE_U] + aggregate->V_nn_error +
                 aggregate->error[C_U] + aggregate->error[B_U]),
          "molecular DC, DCG and DCB sums close to the independent operator references");
    CHECK(sym->used.n_ops == 12 && strcmp(sym->used.schoenflies, "D3h") == 0,
          "the regional calculation used the exact 12-operation D3h group");
}

int main(void)
{
    char path[1024];
    const int n = snprintf(path, sizeof(path), "%s/test_4c_adaptive_regional_d3h.wfx", AIM_BINARY_DIR);
    CHECK(n > 0 && (size_t)n < sizeof(path), "synthetic WFX path fits");
    if (n <= 0 || (size_t)n >= sizeof(path)) return 1;
    (void)remove(path);
    CHECK(write_d3h_spinors(path), "write the normalized synthetic D3h Kramers pair");
    if (failed) { (void)remove(path); return 1; }

    int32_t rc = AIM_OK;
    aim_wfx_4c_density *density = aim_wfx_4c_density_load_state(path, 1, "CI_UNRELAXED", &rc);
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(density && rc == AIM_OK && ctx, "load the hypothetical determinant and create its AIM context (%d)", rc);
    if (!density || !ctx || failed) goto cleanup;

    aim_sym_state *built = NULL;
    rc = aim_sym_state_build_4c(ctx, density, &built);
    CHECK(rc == AIM_OK && built && built->certificate_kind == AIM_SYM_CERT_ORBITAL &&
          built->found.n_ops == 12 && built->used.n_ops == 12 && strcmp(built->used.schoenflies, "D3h") == 0 &&
          built->tols.state_tol > 0.0 && isfinite(built->worst_kept_ratio) &&
          built->worst_kept_ratio * built->tols.state_tol <= 1e-8,
          "automatic occupied-spinor proof certifies all 12 D3h operations (%d)", rc);
    if (rc != AIM_OK || !built || failed) {
        aim_sym_state_free(built);
        goto cleanup;
    }
    aim_sym_state_install(ctx, built);
    const aim_sym_state *sym = aim_sym_state_installed(ctx);
    aim_sym_site_wedge site_wedge = {0};
    rc = aim_sym_build_site_wedge(&sym->used, 0, density->atom_xyz, &site_wedge);
    CHECK(rc == AIM_OK && site_wedge.n_stab_ops == 4 && site_wedge.has_wedge_sector &&
          site_wedge.n_fold_phi == 2 && site_wedge.mirror_phi && !site_wedge.mirror_z &&
          fabs(site_wedge.weight_mult - 4.0) < 2e-8 &&
          fabs((site_wedge.phi_max - site_wedge.phi_min) - 0.5 * AIM_PI) < 2e-8,
          "the D3h vertex stabilizer supplies C2 rotation plus its phi-reflection coset");
    aim_sym_site_wedge_free(&site_wedge);
    if (failed || rc != AIM_OK) goto cleanup;

    aim_density_source source;
    rc = aim_wfx_4c_density_as_source(density, &source);
    aim_cp cps[16];
    aim_cp_search_report search = {0};
    const aim_cp_search_options cp_options = {1e-14, 16.0, 6, 0};
    if (rc == AIM_OK) rc = aim_search_critical_points_source(ctx, &source, &cp_options, 16, cps, &search);
    printf("synthetic_D3h_4c symmetry=%s operations=%d/%d CP=(%d,%d,%d,%d)\n",
           sym ? sym->used.schoenflies : "none", sym ? sym->n_used : 0, sym ? sym->n_found : 0,
           search.counts_nbrc[0], search.counts_nbrc[1], search.counts_nbrc[2], search.counts_nbrc[3]);
    CHECK(rc == AIM_OK && search.n_found == 7 && search.n_written == 7 && search.euler == 1 &&
          search.counts_nbrc[0] == 3 && search.counts_nbrc[1] == 3 &&
          search.counts_nbrc[2] == 1 && search.counts_nbrc[3] == 0 &&
          search.n_degenerate == 0 && search.n_local_test_failed == 0 &&
          !(search.status_flags & ~AIM_CPS_BELOW_FLOOR_ZEROS),
          "the exact spatial J0 topology is three maxima, three bond saddles, one ring point, and no other CPs (%d)", rc);
    if (failed || rc != AIM_OK) goto cleanup;

    int maxima = 0, bonds = 0, rings = 0;
    int maxima_at_vertex[3] = {0, 0, 0};
    for (int i = 0; i < search.n_written; ++i) {
        const aim_cp *cp = &cps[i];
        if (cp->type == AIM_CP_ATTRACTOR) {
            ++maxima;
            CHECK(cp->rank == 3 && cp->signature == -3 && cp->local_test_passed,
                  "J0 maximum %d passes the rank-3 signature test", maxima);
            double nearest = INFINITY;
            int nearest_atom = -1;
            for (int a = 0; a < 3; ++a) {
                double d2 = 0.0;
                for (int q = 0; q < 3; ++q) {
                    const double d = cp->xyz[q] - density->atom_xyz[3 * a + q];
                    d2 += d * d;
                }
                const double distance = sqrt(d2);
                if (distance < nearest) { nearest = distance; nearest_atom = a; }
            }
            CHECK(nearest < 0.08, "each nuclear J0 maximum remains near one equilateral vertex");
            if (nearest_atom >= 0) ++maxima_at_vertex[nearest_atom];
        } else if (cp->type == AIM_CP_BOND) {
            ++bonds;
            CHECK(cp->rank == 3 && cp->signature == -1 && cp->local_test_passed,
                  "bond point %d passes the rank-3 signature test", bonds);
        } else if (cp->type == AIM_CP_RING) {
            ++rings;
            CHECK(cp->rank == 3 && cp->signature == 1 && cp->local_test_passed,
                  "ring point passes the rank-3 signature test");
        }
    }
    CHECK(maxima == 3 && bonds == 3 && rings == 1, "all seven critical points have the expected local types");
    for (int a = 0; a < 3; ++a)
        CHECK(maxima_at_vertex[a] == 1, "one verified J0 maximum belongs to vertex %d", a);
    if (failed) goto cleanup;

    double ref_n, ref_t, ref_vne, ref_dipole[3], dc, dcg, dcb;
    rc = aim_4c_mol_ref_1e(ctx, density, &ref_n, &ref_t, &ref_vne, ref_dipole);
    if (rc == AIM_OK) rc = aim_4c_mol_ref_energy(ctx, density, AIM_4C_BIE_COULOMB, &dc);
    if (rc == AIM_OK) rc = aim_4c_mol_ref_energy(ctx, density, AIM_4C_BIE_GAUNT, &dcg);
    if (rc == AIM_OK) rc = aim_4c_mol_ref_energy(ctx, density, AIM_4C_BIE_BREIT, &dcb);
    CHECK(rc == AIM_OK && fabs(ref_n - 2.0) < 1e-11 && isfinite(ref_t) && isfinite(ref_vne) &&
          isfinite(dc) && isfinite(dcg) && isfinite(dcb), "independent N/T/Vne and DC/DCG/DCB references (%d)", rc);
    if (rc != AIM_OK || failed) goto cleanup;

    const double nn = 3.0 / side;
    const double coulomb = dc - ref_t - ref_vne - nn;
    printf("independent DC %.17g DCG %.17g DCB %.17g Coulomb %.17g Gaunt %.17g retardation %.17g\n",
           dc, dcg, dcb, coulomb, dcg - dc, dcb - dcg);
    const double reference[COUNT] = {
        ref_n, ref_t, ref_vne, ref_vne, coulomb, coulomb, dcg - dc, dcg - dc,
        dcb - dcg, dcb - dcg, dcb - dc, dcb - dc
    };
    /* Both Kramers partners have the same real large-component spatial orbital. Its RKB transition currents
     * are curls of the squared orbital times constant spin matrices, and hence have zero divergence. The
     * longitudinal retardation contribution vanishes; the transverse Gaunt term remains nonzero. */
    CHECK(fabs(dcg - dc) > 1e-8 && fabs(dcb - dcg) < 1e-12,
          "the Kramers RKB pair has nonzero Gaunt and vanishing longitudinal retardation");
    if (failed) goto cleanup;

    aim_4c_regional_field_result result = {0};
    rc = aim_wfx_4c_bie_regional_field(ctx, density, cps, &search, AIM_4C_BIE_BREIT,
                                        population_tolerance, energy_tolerance, 60000, &result);
    CHECK(rc == AIM_OK, "adaptive D3h regional integration (%d): %s", rc, aim_last_error_detail());
    if (rc == AIM_OK) verify_regional(sym, &result, reference, nn, ref_dipole, dc, dcg, dcb);
    aim_4c_regional_field_result_free(&result);

cleanup:
    if (ctx) aim_sym_state_clear(ctx);
    aim_wfx_4c_density_destroy(density);
    aim_ctx_destroy(ctx);
    (void)remove(path);
    if (failed) return 1;
    puts("synthetic determinant only; spatial J0 selector M1=open signed Dirac K2=open joint=NA worldtube=NA");
    return 0;
}
