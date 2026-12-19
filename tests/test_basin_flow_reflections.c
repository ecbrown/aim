/* Targeted synthetic verification of the coordinate reflections of the zero-flux flow.
 * The two-centre fixture is written and reloaded as WFX so it exercises the same exact primitive/channel proof used for
 * imported WFX wavefunctions.
 *
 * The certified planes are a property of the state, not a count: the shared symmetry certificate lists every plane of
 * the group that it certifies (a molecule on an axis has a plane at every azimuth), and each of them must be a true
 * symmetry of the density, must leave the dipole of every basin that it contains with no component along its normal,
 * and the three coordinate planes must be among them when the fixture has them. The exact coordinate reflections of the
 * primitive/channel proof (n_bk_mirror_planes) are checked separately: they do not depend on any unused centre.
 *
 *   1. H-H on the z axis: the planes are certified, are symmetries of the density, and the flow integrates one
 *      representative with the results of the C1 flow within the error estimates the two report.
 *   2. an unequal channel coefficient and spin-labelled channels break the z reflection: it is not certified and the two
 *      basins are integrated separately.
 *   3. the same H-H with an unused zero-charge centre 10 A away: the centre is part of the declared geometry, so the
 *      group about the geometry is the axial group without the reflection through the midpoint; the planes it certifies
 *      are symmetries of the density, and the exact coordinate reflections are found as before.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_internal.h"
#include "aim_test_planes.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CHECK(c, ...)                                                                                              \
    do {                                                                                                           \
        if (!(c)) {                                                                                                \
            fprintf(stderr, "FAIL: " __VA_ARGS__);                                                               \
            fputc('\n', stderr);                                                                                  \
            return 1;                                                                                             \
        }                                                                                                          \
    } while (0)

static aim_wfn *make_fixture(int asymmetric_channel, int split_spin, int with_ghost, int32_t *status)
{
    const double charges[3] = {1.0, 1.0, 0.0};
    const double xyz[9] = {0.0, 0.0, -2.0, 0.0, 0.0, 2.0, 0.0, 0.0, 18.897261259};
    const int32_t center[4] = {0, 0, 1, 1};
    const int32_t powers[12] = {0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 1};
    const double exponent[4] = {0.8, 0.65, 0.8, 0.65};
    const double occupation[2] = {1.0, 1.0};
    const double p = asymmetric_channel ? -0.27 : -0.25;
    const double coefficients[8] = {1.0, 0.25, 0.0, 0.0, 0.0, 0.0, 1.0, p};
    aim_wfn *wfn = aim_wfn_create_raw_prims(with_ghost ? 3 : 2, charges, xyz, 4, center, NULL, powers, exponent, 2, occupation,
                                               coefficients, NULL, 0, NULL, NULL, status);
    if (!wfn) return NULL;
    free(wfn->no_spin);
    wfn->no_spin = (uint8_t *)calloc(2u, sizeof(*wfn->no_spin));
    if (!wfn->no_spin) {
        aim_wfn_destroy(wfn);
        if (status) *status = AIM_ERR_NOMEM;
        return NULL;
    }
    wfn->no_spin[0] = AIM_SPIN_ALPHA;
    wfn->no_spin[1] = split_spin ? AIM_SPIN_BETA : AIM_SPIN_ALPHA;
    return wfn;
}

static int run_flow(aim_ctx *ctx, const aim_wfn *wfn, int c1, aim_basin_flow_result *res, aim_density_basins_report *rep,
                    int32_t *n_unique, const char *what)
{
    aim_basin_flow_options options = {1e-9, 2e-6, 2e-3, 128, 96};
    const int32_t rc = aim_integrate_density_basins_flow_sym(ctx, wfn, NULL, &options, c1 ? AIM_SYM_C1 : AIM_SYM_MAXIMAL, 8, res, rep,
                                                              n_unique);
    CHECK(rc == AIM_OK || rc == AIM_ERR_CONVERGE, "%s: %s flow status %d", what, c1 ? "C1" : "symmetric", (int)rc);
    return 0;
}

static int load_fixture(const char *path, int asymmetric, int split_spin, int with_ghost, aim_wfn **out)
{
    int32_t st = 0;
    aim_wfn *source = make_fixture(asymmetric, split_spin, with_ghost, &st);
    CHECK(source != NULL && st == AIM_OK, "raw primitive fixture (%d)", (int)st);
    CHECK(aim_wfn_natoms(source) == (with_ghost ? 3 : 2), "the fixture has %d atoms", (int)aim_wfn_natoms(source));
    CHECK(aim_wfn_write_wfx3(source, path) == AIM_OK, "write the WFX fixture");
    aim_wfn_destroy(source);
    *out = aim_wfn_load_wfx(path, &st);
    CHECK(*out != NULL && st == AIM_OK, "reload the WFX fixture (%d)", (int)st);
    CHECK(aim_wfn_natoms(*out) == (with_ghost ? 3 : 2), "the reload has %d atoms", (int)aim_wfn_natoms(*out));
    return 0;
}

int main(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "context creation");
    const char *path = AIM_BINARY_DIR "/test_basin_flow_reflections.wfx";
    aim_wfn *wfn = NULL;
    aim_basin_flow_result projected[8], reference[8], ordinary[8];
    aim_density_basins_report projected_report, reference_report, ordinary_report;
    int32_t n_unique = -1;

    /* 1. H-H on the z axis */
    if (load_fixture(path, 0, 0, 0, &wfn)) return 1;
    CHECK(wfn->n_bk_mirror_planes == 3 && aim_test_has_coordinate_plane(wfn->n_bk_mirror_planes, &wfn->bk_mirror_normals[0][0], wfn->bk_mirror_cbar, 0) &&
              aim_test_has_coordinate_plane(wfn->n_bk_mirror_planes, &wfn->bk_mirror_normals[0][0], wfn->bk_mirror_cbar, 1) &&
              aim_test_has_coordinate_plane(wfn->n_bk_mirror_planes, &wfn->bk_mirror_normals[0][0], wfn->bk_mirror_cbar, 2),
          "the exact coordinate reflections were not populated cleanly (%d)", (int)wfn->n_bk_mirror_planes);
    CHECK(wfn->n_mirror_planes >= 3 && aim_test_has_coordinate_plane(wfn->n_mirror_planes, &wfn->mirror_normals[0][0], wfn->mirror_cbar, 0) &&
              aim_test_has_coordinate_plane(wfn->n_mirror_planes, &wfn->mirror_normals[0][0], wfn->mirror_cbar, 1) &&
              aim_test_has_coordinate_plane(wfn->n_mirror_planes, &wfn->mirror_normals[0][0], wfn->mirror_cbar, 2),
          "the certified planes (%d) do not include the three coordinate planes", (int)wfn->n_mirror_planes);
    if (aim_test_planes_are_symmetries(ctx, wfn, wfn->n_mirror_planes, &wfn->mirror_normals[0][0], wfn->mirror_cbar, "certified")) return 1;
    if (aim_test_planes_are_symmetries(ctx, wfn, wfn->n_bk_mirror_planes, &wfn->bk_mirror_normals[0][0], wfn->bk_mirror_cbar, "coordinate")) return 1;
    printf("H-H: %d certified planes and %d exact coordinate reflections\n", (int)wfn->n_mirror_planes, (int)wfn->n_bk_mirror_planes);

    if (run_flow(ctx, wfn, 0, projected, &projected_report, &n_unique, "H-H")) return 1;
    if (run_flow(ctx, wfn, 1, reference, &reference_report, NULL, "H-H")) return 1;
    const int32_t ordinary_status = aim_integrate_density_basins_flow(ctx, wfn, NULL, &(aim_basin_flow_options){1e-9, 2e-6, 2e-3, 128, 96}, 8,
                                                                      ordinary, &ordinary_report);
    CHECK(ordinary_status == AIM_OK || ordinary_status == AIM_ERR_CONVERGE, "ordinary flow status %d", (int)ordinary_status);
    CHECK(ordinary_report.n_basins == projected_report.n_basins &&
              memcmp(ordinary, projected, (size_t)projected_report.n_basins * sizeof(*projected)) == 0 &&
              memcmp(&ordinary_report, &projected_report, sizeof(ordinary_report)) == 0,
          "the ordinary flow API no longer matches the certified AIM_SYM_MAXIMAL flow");
    CHECK(projected_report.n_basins == 2 && reference_report.n_basins == 2, "expected two attractor basins, got %d and %d",
          (int)projected_report.n_basins, (int)reference_report.n_basins);
    CHECK(projected_report.search.euler == 1 && reference_report.search.euler == 1 &&
              projected_report.search.n_written == reference_report.search.n_written &&
              projected_report.search.n_found == reference_report.search.n_found,
          "the symmetry changed the full-box critical-point list");
    CHECK(n_unique == 1, "the certified z reflection should integrate one representative, got %d", (int)n_unique);
    if (aim_test_flows_agree(projected, reference, 2, "H-H")) return 1;
    if (aim_test_fixed_plane_dipoles_vanish(wfn, projected, 2, "H-H")) return 1;
    for (int32_t i = 0; i < 2; ++i) {
        CHECK(fabs(projected[i].dipole[0]) <= 1e-14 && fabs(projected[i].dipole[1]) <= 1e-14 &&
                  projected[i].estimated_error[1] <= 1e-14 && projected[i].estimated_error[2] <= 1e-14 &&
                  projected[i].estimated_angular_error[1] <= 1e-14 && projected[i].estimated_angular_error[2] <= 1e-14 &&
                  projected[i].estimated_radial_error[1] <= 1e-14 && projected[i].estimated_radial_error[2] <= 1e-14,
              "basin %d: the axial stabilizer left a transverse dipole or its error estimate", (int)i);
    }
    CHECK(projected[0].n_streams < reference[0].n_streams + reference[1].n_streams,
          "the fixed axial sector did not reduce traced streams (%lld against %lld)", (long long)projected[0].n_streams,
          (long long)(reference[0].n_streams + reference[1].n_streams));
    for (int32_t m = 0; m < 6; ++m) {
        const double split = projected[0].estimated_angular_error[m] + projected[0].estimated_radial_error[m];
        CHECK(fabs(projected[0].estimated_error[m] - split) <= 1e-14 * fmax(1.0, split),
              "projected estimate %d does not include its angular and radial pieces", (int)m);
    }
    CHECK(projected[0].dipole[2] * projected[1].dipole[2] <= 0.0, "the z reflection did not transform the partner dipole");
    /* the populations are clean: the fixture is not normalized (its basins hold 5.68 electrons, not the 2 of the occupations), so the
     * reference is the C1 flow and the partner basin, within the error estimates of each */
    {
        const double e_sum = projected[0].estimated_error[0] + projected[1].estimated_error[0] + reference[0].estimated_error[0] +
                             reference[1].estimated_error[0];
        CHECK(fabs(projected_report.sum_N - reference_report.sum_N) <= 2.0 * e_sum + 1e-9 &&
                  fabs(projected[0].N - projected[1].N) <= 2.0 * (projected[0].estimated_error[0] + projected[1].estimated_error[0]) + 1e-9 &&
                  projected[0].N > 1.0 && projected[1].N > 1.0 && isfinite(projected_report.sum_N),
              "the populations are not clean: sums %.9f and %.9f, basins %.9f and %.9f", projected_report.sum_N, reference_report.sum_N,
              projected[0].N, projected[1].N);
    }

    aim_basin_flow_options failed_launch_options = {1e-9, 2e-6, 2e-3, 128, 96};
    failed_launch_options.density_cutoff = 1.0e6;
    aim_basin_flow_result failed_launch[8];
    aim_density_basins_report failed_launch_report;
    int32_t failed_launch_unique = -1;
    const int32_t failed_launch_status = aim_integrate_density_basins_flow_sym(
        ctx, wfn, NULL, &failed_launch_options, AIM_SYM_C1, 8,
        failed_launch, &failed_launch_report, &failed_launch_unique);
    CHECK(failed_launch_status == AIM_ERR_CONVERGE && failed_launch_report.n_basins == 2 &&
              failed_launch_unique == 0 && !failed_launch[0].launch_samples_passed &&
              !failed_launch[1].launch_samples_passed,
          "unique count includes basins that fail sampled launch checks: status=%d count=%d flags=%d",
          (int)failed_launch_status, (int)failed_launch_unique, (int)failed_launch_report.status_flags);
    aim_wfn_destroy(wfn);

    /* 2. an unequal channel coefficient, and spin-labelled channels: the z reflection is not a symmetry of the state */
    for (int variant = 0; variant < 2; ++variant) {
        const char *what = variant == 0 ? "unequal channel" : "spin-labelled channels";
        if (load_fixture(path, variant == 0, variant == 1, 0, &wfn)) return 1;
        if (variant == 1) {
            CHECK(wfn->no_spin && wfn->no_spin[0] == AIM_SPIN_ALPHA && wfn->no_spin[1] == AIM_SPIN_BETA, "WFX spin channel labels were not retained");
        }
        CHECK(!aim_test_has_coordinate_plane(wfn->n_mirror_planes, &wfn->mirror_normals[0][0], wfn->mirror_cbar, 2) &&
                  !aim_test_has_coordinate_plane(wfn->n_bk_mirror_planes, &wfn->bk_mirror_normals[0][0], wfn->bk_mirror_cbar, 2),
              "%s: the z reflection was certified although it is not a symmetry of the state", what);
        if (aim_test_planes_are_symmetries(ctx, wfn, wfn->n_mirror_planes, &wfn->mirror_normals[0][0], wfn->mirror_cbar, what)) return 1;
        n_unique = -1;
        if (run_flow(ctx, wfn, 0, projected, &projected_report, &n_unique, what)) return 1;
        /* every basin is integrated on its own: none is the image of another (the unequal channel also leaves two weak maxima in
         * the tails of this unnormalized fixture, which are basins of their own as well) */
        CHECK(projected_report.n_basins >= 2 && n_unique == projected_report.n_basins && projected[0].n_streams > 0 && projected[1].n_streams > 0,
              "%s: a basin was integrated as the image of another (%d basins, %d unique)", what, (int)projected_report.n_basins, (int)n_unique);
        aim_wfn_destroy(wfn);
    }

    /* 3. an unused zero-charge centre 10 A away is part of the declared geometry */
    if (load_fixture(path, 0, 0, 1, &wfn)) return 1;
    CHECK(wfn->n_bk_mirror_planes == 3 && aim_test_has_coordinate_plane(wfn->n_bk_mirror_planes, &wfn->bk_mirror_normals[0][0], wfn->bk_mirror_cbar, 0) &&
              aim_test_has_coordinate_plane(wfn->n_bk_mirror_planes, &wfn->bk_mirror_normals[0][0], wfn->bk_mirror_cbar, 1) &&
              aim_test_has_coordinate_plane(wfn->n_bk_mirror_planes, &wfn->bk_mirror_normals[0][0], wfn->bk_mirror_cbar, 2),
          "with an unused centre the exact coordinate reflections were not populated cleanly (%d)", (int)wfn->n_bk_mirror_planes);
    CHECK(wfn->n_mirror_planes >= 2 && aim_test_has_coordinate_plane(wfn->n_mirror_planes, &wfn->mirror_normals[0][0], wfn->mirror_cbar, 0) &&
              aim_test_has_coordinate_plane(wfn->n_mirror_planes, &wfn->mirror_normals[0][0], wfn->mirror_cbar, 1),
          "with an unused centre the planes through the axis are not certified (%d)", (int)wfn->n_mirror_planes);
    if (aim_test_planes_are_symmetries(ctx, wfn, wfn->n_mirror_planes, &wfn->mirror_normals[0][0], wfn->mirror_cbar, "ghost: certified")) return 1;
    if (aim_test_planes_are_symmetries(ctx, wfn, wfn->n_bk_mirror_planes, &wfn->bk_mirror_normals[0][0], wfn->bk_mirror_cbar, "ghost: coordinate")) return 1;
    printf("H-H with an unused centre: %d certified planes and %d exact coordinate reflections\n", (int)wfn->n_mirror_planes,
           (int)wfn->n_bk_mirror_planes);
    n_unique = -1;
    if (run_flow(ctx, wfn, 0, projected, &projected_report, &n_unique, "H-H with an unused centre")) return 1;
    if (run_flow(ctx, wfn, 1, reference, &reference_report, NULL, "H-H with an unused centre")) return 1;
    CHECK(projected_report.n_basins == 2 && reference_report.n_basins == 2 && (n_unique == 1 || n_unique == 2), "H-H with an unused centre: %d basins, %d unique",
          (int)projected_report.n_basins, (int)n_unique);
    if (aim_test_flows_agree(projected, reference, 2, "H-H with an unused centre")) return 1;
    if (aim_test_fixed_plane_dipoles_vanish(wfn, projected, 2, "H-H with an unused centre")) return 1;
    aim_wfn_destroy(wfn);

    aim_ctx_destroy(ctx);
    (void)remove(path);
    puts("PASS: certified reflections of the flow, and the C1 comparison");
    return 0;
}
