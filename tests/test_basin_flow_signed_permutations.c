/* Targeted WFX round-trip test for exact signed-axis permutation basin orbits.
 * The symmetric four-centre density admits x/y exchange; changing one occupied
 * channel weight is an asymmetric control that must fail that certificate.
 *
 * The planes that the shared certificate lists are checked as properties (each is a symmetry of the density, the dipole
 * of a basin on a plane has no component along its normal, the coordinate planes are among them when the group has them),
 * not as a count: the D4h fixture has the five planes of its group, and the exact coordinate reflections of the
 * primitive/channel proof are the three of them that the flow's signed permutations use.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"
#include "aim_test_planes.h"
#include "aim_test_threads.h"

#include <fenv.h>
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CHECK(condition, ...)                                                                                     \
    do {                                                                                                          \
        if (!(condition)) {                                                                                       \
            fprintf(stderr, "FAIL: ");                                                                           \
            fprintf(stderr, __VA_ARGS__);                                                                         \
            fputc('\n', stderr);                                                                                  \
            return 1;                                                                                             \
        }                                                                                                         \
    } while (0)

static aim_wfn *load_fixture(const char *path, int asymmetric, int tetrahedral, int32_t *status)
{
    const double charges[4] = {1.0, 1.0, 1.0, 1.0};
    const double xy_xyz[12] = {1.5, 0.0, 0.0, -1.5, 0.0, 0.0, 0.0, 1.5, 0.0, 0.0, -1.5, 0.0};
    const double tetra_xyz[12] = {1.5, 1.5, 1.5, 1.5, -1.5, -1.5,
                                  -1.5, 1.5, -1.5, -1.5, -1.5, 1.5};
    const double *xyz = tetrahedral ? tetra_xyz : xy_xyz;
    const double occupations[4] = {1.0, 1.0, 1.0, asymmetric ? 0.5 : 1.0};
    int32_t center[16], powers[48] = {0};
    double exponents[16];
    double coefficients[64] = {0.0};
    for (int32_t atom = 0; atom < 4; ++atom) {
        for (int32_t component = 0; component < 4; ++component) {
            const int32_t primitive = 4 * atom + component;
            center[primitive] = atom;
            exponents[primitive] = 0.8;
        }
        powers[(size_t)(4 * atom + 1) * 3u] = 1;
        powers[(size_t)(4 * atom + 2) * 3u + 1u] = 1;
        powers[(size_t)(4 * atom + 3) * 3u + 2u] = 1;
        coefficients[(size_t)atom * 16u + (size_t)(4 * atom)] = 1.0;
    }
    aim_wfn *source = aim_wfn_create_raw_prims(4, charges, xyz, 16, center, NULL, powers, exponents,
                                                  4, occupations, coefficients, NULL, 0, NULL, NULL, status);
    if (!source) return NULL;
    if (aim_wfn_write_wfx3(source, path) != AIM_OK) {
        aim_wfn_destroy(source);
        if (status) *status = AIM_ERR_IO;
        return NULL;
    }
    aim_wfn_destroy(source);
    return aim_wfn_load_wfx(path, status);
}

static aim_wfn *load_translated_c2_fixture(const char *path, int asymmetric, int32_t *status)
{
    const double charges[4] = {1.0, 1.0, 1.0, 1.0};
    const double z_low = -0.07566120891403975;
    const double z_high = 1.200798358224205;
    const double xyz[12] = {1.0, 2.0, z_low, -1.0, -2.0, z_low,
                            3.0, 4.0, z_high, -3.0, -4.0, z_high};
    const int32_t centers[4] = {0, 1, 2, 3};
    const int32_t powers[12] = {0};
    const double exponents[4] = {0.8, 0.8, 0.8, 0.8};
    const double occupations[2] = {1.0, 1.0};
    const double coefficients[8] = {1.0, asymmetric ? 0.75 : 1.0, 0.0, 0.0,
                                    0.0, 0.0, 1.0, 1.0};
    aim_wfn *source = aim_wfn_create_raw_prims(4, charges, xyz, 4, centers, NULL, powers, exponents,
                                                   2, occupations, coefficients, NULL, 0, NULL, NULL, status);
    if (!source) return NULL;
    if (aim_wfn_write_wfx3(source, path) != AIM_OK) {
        aim_wfn_destroy(source);
        if (status) *status = AIM_ERR_IO;
        return NULL;
    }
    aim_wfn_destroy(source);
    return aim_wfn_load_wfx(path, status);
}

static int has_xy_swap(const aim_wfn *wfn)
{
    for (int32_t i = 0; i < wfn->n_bk_signed_permutations; ++i) {
        const aim_bk_signed_permutation *operation = &wfn->bk_signed_permutations[i];
        if (operation->target_axis[0] == 1 && operation->target_axis[1] == 0 && operation->target_axis[2] == 2) {
            return 1;
        }
    }
    return 0;
}

static int has_identity_operation(const aim_wfn *wfn)
{
    for (int32_t i = 0; i < wfn->n_bk_signed_permutations; ++i) {
        const aim_bk_signed_permutation *operation = &wfn->bk_signed_permutations[i];
        if (operation->target_axis[0] == 0 && operation->target_axis[1] == 1 && operation->target_axis[2] == 2 &&
            operation->sign[0] == 1 && operation->sign[1] == 1 && operation->sign[2] == 1) return 1;
    }
    return 0;
}

static int has_xy_c2_operation(const aim_wfn *wfn)
{
    for (int32_t i = 0; i < wfn->n_bk_signed_permutations; ++i) {
        const aim_bk_signed_permutation *operation = &wfn->bk_signed_permutations[i];
        if (operation->target_axis[0] == 0 && operation->target_axis[1] == 1 && operation->target_axis[2] == 2 &&
            operation->sign[0] == -1 && operation->sign[1] == -1 && operation->sign[2] == 1) return 1;
    }
    return 0;
}

static int has_mirror_axis(const aim_wfn *wfn, int axis)
{
    if (!wfn || axis < 0 || axis > 2) return 0;
    for (int32_t plane = 0; plane < wfn->n_bk_mirror_planes; ++plane) {
        int exact_axis = 1;
        for (int32_t k = 0; k < 3; ++k) {
            const double expected = k == axis ? 1.0 : 0.0;
            if (wfn->bk_mirror_normals[plane][k] != expected) exact_axis = 0;
        }
        if (exact_axis) return 1;
    }
    return 0;
}

static aim_wfn *make_duplicate_channel_fixture(int mismatch, int32_t *status)
{
    const double charge[1] = {4.0};
    const double xyz[3] = {0.0, 0.0, 0.0};
    const int32_t center[4] = {0, 0, 0, 0};
    const int32_t powers[12] = {0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1};
    const double exponents[4] = {0.8, 0.8, 0.8, 0.8};
    double occupations[4] = {1.0, 1.0, 1.0, 1.0};
    /* Two exact duplicate channels in each class. A y reflection swaps the
     * [s + p_y] and [s - p_y] classes, so the mirror proof must pair the
     * duplicate rows as a deterministic involution. */
    double coefficients[16] = {1.0, 0.0, 1.0, 0.0,
                                1.0, 0.0, 1.0, 0.0,
                                1.0, 0.0, -1.0, 0.0,
                                1.0, 0.0, -1.0, 0.0};
    aim_wfn *wfn = aim_wfn_create_raw_prims(1, charge, xyz, 4, center, NULL, powers, exponents,
                                                4, occupations, coefficients, NULL, 0, NULL, NULL, status);
    if (!wfn) return NULL;
    wfn->no_spin = (uint8_t *)malloc((size_t)wfn->n_no * sizeof(*wfn->no_spin));
    if (!wfn->no_spin) {
        aim_wfn_destroy(wfn);
        if (status) *status = AIM_ERR_NOMEM;
        return NULL;
    }
    for (int32_t i = 0; i < wfn->n_no; ++i) wfn->no_spin[i] = AIM_SPIN_ALPHA;
    if (mismatch == 1) wfn->no_spin[3] = AIM_SPIN_BETA;
    if (mismatch == 2) {
        wfn->no_occ[3] = 0.5;
        wfn->nelec -= 0.5;
    }
    if (mismatch == 3) {
        wfn->no_C[3u * (size_t)wfn->nao + 2u] = 0.0;
        wfn->no_C[3u * (size_t)wfn->nao + 3u] = 1.0;
    }
    return wfn;
}

static int run_duplicate_channel_case(const char *path, int mismatch)
{
    static const char *const label[] = {"equal duplicate channels", "spin mismatch", "occupation mismatch",
                                        "missing coefficient partner"};
    int32_t status = AIM_OK;
    aim_wfn *wfn = make_duplicate_channel_fixture(mismatch, &status);
    CHECK(wfn != NULL && status == AIM_OK, "create %s fixture (%d)", label[mismatch], (int)status);
    CHECK(wfn->n_no == 4 && wfn->nao == 4, "%s fixture has unexpected channel/AO dimensions", label[mismatch]);
    double occupations_before[4], coefficients_before[16];
    uint8_t spins_before[4];
    memcpy(occupations_before, wfn->no_occ, sizeof(occupations_before));
    memcpy(coefficients_before, wfn->no_C, sizeof(coefficients_before));
    memcpy(spins_before, wfn->no_spin, sizeof(spins_before));
    const double nelec_before = wfn->nelec;

    const int32_t write_status = aim_wfn_write_wfx3(wfn, path);
    aim_wfn_destroy(wfn);
    CHECK(write_status == AIM_OK, "%s fixture WFX write status %d", label[mismatch], (int)write_status);
    wfn = aim_wfn_load_wfx(path, &status);
    CHECK(wfn != NULL && status == AIM_OK, "%s fixture WFX load status %d", label[mismatch], (int)status);
    CHECK(memcmp(occupations_before, wfn->no_occ, sizeof(occupations_before)) == 0 &&
              memcmp(coefficients_before, wfn->no_C, sizeof(coefficients_before)) == 0 &&
              memcmp(spins_before, wfn->no_spin, sizeof(spins_before)) == 0 && wfn->nelec == nelec_before,
          "%s WFX certificate changed occupations, coefficients, spins, or electron count", label[mismatch]);
    CHECK(wfn->n_bk_signed_permutations >= 1,
          "%s fixture did not retain its identity certificate", label[mismatch]);
    if (mismatch == 0) {
        CHECK(has_mirror_axis(wfn, 1),
              "duplicate equal-weight/spin channels did not certify their y-reflection orbit");
    } else {
        CHECK(!has_mirror_axis(wfn, 1), "%s falsely certified a y-reflection orbit", label[mismatch]);
    }
    aim_wfn_destroy(wfn);
    (void)remove(path);
    return 0;
}

static int run_translated_c2_case(const char *path, int asymmetric)
{
    const double z_low = -0.07566120891403975;
    const double z_high = 1.200798358224205;
    const double expected_z_center = 0.5625685746550826;
    const double z_center = 0.5 * (z_low + z_high);
    CHECK(z_center == expected_z_center && z_center + (z_low - z_center) != z_low,
          "translated-axis fixture no longer exposes rounded identity reconstruction");

    int32_t status = AIM_OK;
    aim_wfn *wfn = load_translated_c2_fixture(path, asymmetric, &status);
    CHECK(wfn != NULL && status == AIM_OK, "load translated C2 WFX fixture (%d)", (int)status);
    CHECK(wfn->n_bk_mirror_planes == 0,
          "translated C2 %s fixture certified %d coordinate mirrors; expected none",
          asymmetric ? "asymmetric" : "symmetric", (int)wfn->n_bk_mirror_planes);
    CHECK(has_identity_operation(wfn),
          "translated C2 %s fixture lost the identity certificate (%d operations)",
          asymmetric ? "asymmetric" : "symmetric", (int)wfn->n_bk_signed_permutations);
    CHECK(wfn->bk_signed_permutation_center[2] == expected_z_center,
          "translated spectator-axis center %.17g differs from expected %.17g",
          wfn->bk_signed_permutation_center[2], expected_z_center);
    if (asymmetric) {
        CHECK(!has_xy_c2_operation(wfn), "asymmetric occupied-channel control falsely certified the exact C2");
        CHECK(wfn->n_bk_signed_permutations == 1,
              "asymmetric C2 control retained %d operations, expected identity only",
              (int)wfn->n_bk_signed_permutations);
    } else {
        CHECK(has_xy_c2_operation(wfn),
              "exact translated-center C2 was rejected after preserving the spectator z coordinate");
        CHECK(wfn->n_bk_signed_permutations == 2,
              "translated C2 fixture retained %d operations, expected identity and C2",
              (int)wfn->n_bk_signed_permutations);
    }
    aim_wfn_destroy(wfn);
    (void)remove(path);
    return 0;
}

static int run_case(aim_ctx *ctx, const char *path, int asymmetric, int tetrahedral)
{
    int32_t status = AIM_OK;
    aim_wfn *wfn = load_fixture(path, asymmetric, tetrahedral, &status);
    CHECK(wfn != NULL && status == AIM_OK, "load %s WFX fixture (%d)", asymmetric ? "asymmetric" : "symmetric",
          (int)status);
    CHECK(wfn->n_atoms == 4, "WFX round trip retained %d atoms", (int)wfn->n_atoms);

    if (asymmetric) {
        CHECK(!has_xy_swap(wfn), "unequal occupied-channel weight falsely certified an x/y axis swap");
    } else if (tetrahedral) {
        CHECK(wfn->n_bk_mirror_planes == 0, "tetrahedral control unexpectedly has %d single coordinate mirrors",
              (int)wfn->n_bk_mirror_planes);
        for (int axis = 0; axis < 3; ++axis) {
            CHECK(!aim_test_has_coordinate_plane(wfn->n_mirror_planes, &wfn->mirror_normals[0][0], wfn->mirror_cbar, axis),
                  "tetrahedral control certified the coordinate plane of axis %d, which is no symmetry of the tetrahedron", axis);
        }
        CHECK(wfn->n_mirror_planes >= 1, "tetrahedral control: no diagonal plane was certified");
        if (aim_test_planes_are_symmetries(ctx, wfn, wfn->n_mirror_planes, &wfn->mirror_normals[0][0], wfn->mirror_cbar, "tetrahedral")) return 1;
        CHECK(wfn->n_bk_signed_permutations == 24,
              "tetrahedral fixture has %d certified signed permutations, expected 24",
              (int)wfn->n_bk_signed_permutations);
    } else {
        CHECK(wfn->n_bk_mirror_planes == 3, "symmetric fixture has %d certified coordinate mirrors",
              (int)wfn->n_bk_mirror_planes);
        CHECK(wfn->n_mirror_planes >= 3 &&
                  aim_test_has_coordinate_plane(wfn->n_mirror_planes, &wfn->mirror_normals[0][0], wfn->mirror_cbar, 0) &&
                  aim_test_has_coordinate_plane(wfn->n_mirror_planes, &wfn->mirror_normals[0][0], wfn->mirror_cbar, 1) &&
                  aim_test_has_coordinate_plane(wfn->n_mirror_planes, &wfn->mirror_normals[0][0], wfn->mirror_cbar, 2),
              "symmetric fixture: the %d certified planes do not include the three coordinate planes", (int)wfn->n_mirror_planes);
        if (aim_test_planes_are_symmetries(ctx, wfn, wfn->n_mirror_planes, &wfn->mirror_normals[0][0], wfn->mirror_cbar, "swapped-axis")) return 1;
        if (aim_test_planes_are_symmetries(ctx, wfn, wfn->n_bk_mirror_planes, &wfn->bk_mirror_normals[0][0], wfn->bk_mirror_cbar, "coordinate")) return 1;
        CHECK(wfn->n_bk_signed_permutations == 16,
              "symmetric fixture has %d certified signed permutations, expected 16", (int)wfn->n_bk_signed_permutations);
        CHECK(has_xy_swap(wfn), "symmetric fixture did not certify x/y axis exchange");
    }

    if (tetrahedral && !asymmetric) {
        printf("tetrahedral fixture: certified_ops=%d single_mirrors=%d\n",
               (int)wfn->n_bk_signed_permutations, (int)wfn->n_bk_mirror_planes);
        aim_wfn_destroy(wfn);
        return 0;
    }

    const aim_basin_flow_options options = {1e-10, 2e-5, 1e-2, 128, 96};
    aim_basin_flow_result projected[8], reference[8];
    aim_density_basins_report projected_report, reference_report;
    int32_t n_unique = -1;
    const int32_t projected_status = aim_integrate_density_basins_flow_sym(
        ctx, wfn, NULL, &options, AIM_SYM_MAXIMAL, 8, projected, &projected_report, &n_unique);
    CHECK(projected_status == AIM_OK || projected_status == AIM_ERR_CONVERGE,
          "maximal projection status %d", (int)projected_status);
    CHECK(projected_report.n_basins == 4, "projected search found %d attractors, expected four",
          (int)projected_report.n_basins);
    if (asymmetric) {
        CHECK(n_unique == 3, "asymmetric control integrated %d representatives, expected 3", (int)n_unique);
    } else if (tetrahedral) {
        CHECK(n_unique == 1, "single-mirror-free tetrahedral orbit used %d representatives", (int)n_unique);
    } else {
        CHECK(n_unique == 1, "x/y-symmetric fixture integrated %d representatives, expected one", (int)n_unique);
        const int32_t reference_status = aim_integrate_density_basins_flow_sym(
            ctx, wfn, NULL, &options, AIM_SYM_C1, 8, reference, &reference_report, NULL);
        CHECK(reference_status == AIM_OK || reference_status == AIM_ERR_CONVERGE,
              "C1 reference status %d", (int)reference_status);
        CHECK(reference_report.n_basins == 4, "C1 search found %d attractors, expected four",
              (int)reference_report.n_basins);
        CHECK(projected[0].N == projected[1].N && projected[0].N == projected[2].N &&
                  projected[0].N == projected[3].N && projected[0].G == projected[2].G &&
                  projected[0].K == projected[2].K,
              "equivalent basin scalar results were not copied exactly");
        /* the stabilizer of a nucleus keeps no component of its dipole along the normal of any certified plane through it: the
         * basin of the representative has them zero by the projection, and the images of the C4 rotation carry the rounding of
         * cos(pi/2) = 6e-17 (3e-18 of a dipole of 5e-2), which is not a plane that fails */
        if (aim_test_fixed_plane_dipoles_vanish(wfn, projected, 4, "swapped-axis")) return 1;
        CHECK(fabs(projected[0].dipole[1]) == 0.0 && fabs(projected[0].dipole[2]) == 0.0,
              "the representative's dipole kept a component along its fixed planes: %.3e %.3e", projected[0].dipole[1], projected[0].dipole[2]);
        CHECK(fabs(projected[2].dipole[1] - projected[0].dipole[0]) <= 4.0 * DBL_EPSILON * fabs(projected[0].dipole[0]),
              "x/y exchange did not transform the basin dipole as a polar vector: %.17g and %.17g", projected[2].dipole[1],
              projected[0].dipole[0]);
        CHECK(fabs(projected[2].estimated_error[2] - projected[0].estimated_error[1]) <= 4.0 * DBL_EPSILON * projected[0].estimated_error[1] &&
                  fabs(projected[2].estimated_angular_error[2] - projected[0].estimated_angular_error[1]) <=
                      4.0 * DBL_EPSILON * projected[0].estimated_angular_error[1] &&
                  fabs(projected[2].estimated_radial_error[2] - projected[0].estimated_radial_error[1]) <=
                      4.0 * DBL_EPSILON * projected[0].estimated_radial_error[1],
              "x/y exchange did not permute dipole error estimates");
        CHECK(projected[0].n_streams < reference[0].n_streams + reference[1].n_streams +
                                            reference[2].n_streams + reference[3].n_streams,
              "certified signed permutations did not reduce basin integrations");
        /* with the symmetry and without it the results agree within the error estimates that the two report */
        if (aim_test_flows_agree(projected, reference, 4, "swapped-axis")) return 1;
        for (int32_t a = 0; a < 4; ++a) {
            CHECK(fabs(projected[a].N - reference[a].N) < 4e-2 &&
                      fabs(projected[a].G - reference[a].G) < 5e-2 &&
                      fabs(projected[a].K - reference[a].K) < 5e-2,
                  "basin %d projected and C1 scalar results differ", (int)a);
            for (int32_t axis = 0; axis < 3; ++axis) {
                CHECK(fabs(projected[a].dipole[axis] - reference[a].dipole[axis]) < 5e-2,
                      "basin %d projected and C1 dipole component %d differ", (int)a, (int)axis);
            }
        }
    }
    printf("%s fixture: certified_ops=%d unique_basins=%d flows=%lld\n",
           asymmetric ? "asymmetric" : tetrahedral ? "tetrahedral" : "swapped-axis",
           (int)wfn->n_bk_signed_permutations, (int)n_unique, (long long)projected[0].n_streams);
    if (!asymmetric && !tetrahedral && fegetround() == FE_TONEAREST && fesetround(FE_DOWNWARD) == 0) {
        int32_t guard_status = AIM_OK;
        aim_wfn *guard_wfn = aim_wfn_load_wfx(path, &guard_status);
        const int loaded = guard_wfn != NULL && guard_status == AIM_OK;
        const int cleared = loaded && guard_wfn->n_bk_signed_permutations == 0 &&
                            guard_wfn->n_bk_mirror_planes == 0;
        const int restored = fesetround(FE_TONEAREST) == 0;
        aim_wfn_destroy(guard_wfn);
        CHECK(restored, "restore FE_TONEAREST after rounding-mode guard check");
        CHECK(loaded, "reload WFX under directed rounding (%d)", (int)guard_status);
        CHECK(cleared, "symmetry certificate remained active under directed rounding");
    }
    aim_wfn_destroy(wfn);
    return 0;
}

int main(void)
{
    const char *path = AIM_BINARY_DIR "/test_basin_flow_signed_permutations.wfx";
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    if (!ctx) return 1;
    int rc = run_case(ctx, path, 0, 0);
    if (rc == 0) rc = run_case(ctx, path, 1, 0);
    if (rc == 0) rc = run_case(ctx, path, 0, 1);
    aim_ctx_destroy(ctx);
    (void)remove(path);
    const char *duplicate_path = AIM_BINARY_DIR "/test_basin_flow_duplicate_channels.wfx";
    for (int mismatch = 0; mismatch < 4 && rc == 0; ++mismatch) {
        rc = run_duplicate_channel_case(duplicate_path, mismatch);
    }
    const char *translated_c2_path = AIM_BINARY_DIR "/test_basin_flow_translated_c2.wfx";
    const int translated_symmetric_rc = run_translated_c2_case(translated_c2_path, 0);
    const int translated_asymmetric_rc = run_translated_c2_case(translated_c2_path, 1);
    if (rc == 0 && translated_symmetric_rc != 0) rc = translated_symmetric_rc;
    if (rc == 0 && translated_asymmetric_rc != 0) rc = translated_asymmetric_rc;
    if (rc == 0) puts("PASS: exact signed-axis permutation basin orbits");
    return rc;
}
