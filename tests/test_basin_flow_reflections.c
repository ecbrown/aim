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
 *   3. the same H-H with a zero-charge centre 10 A away that nothing sees (no charge, no function, no velocity): the
 *      certificate ignores it, so the planes, the group and the one representative are those of the fixture without it,
 *      the plane through the midpoint included.
 *   4. the same centre when it carries a basis function that has no coefficient in any orbital (a counterpoise ghost): the
 *      density is the same and has the plane, but the centre is part of the declared geometry and no operation maps it
 *      onto a listed centre, so the group is the lower one and the two basins are integrated separately; the exact
 *      coordinate reflections of the primitive/channel proof see it too (the z plane is not among them).
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_internal.h"
#include "aim_test_planes.h"
#include "aim_test_threads.h"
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

/* ghost: 0 none, 1 an unused zero-charge centre 10 A away, 2 the same centre carrying an s function that no orbital uses */
static aim_wfn *make_fixture(int asymmetric_channel, int split_spin, int ghost, int32_t *status)
{
    const double charges[3] = {1.0, 1.0, 0.0};
    const double xyz[9] = {0.0, 0.0, -2.0, 0.0, 0.0, 2.0, 0.0, 0.0, 18.897261259};
    const int32_t center[5] = {0, 0, 1, 1, 2};
    const int32_t powers[15] = {0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 1, 0, 0, 0};
    /* The p_z function (the second and the fourth primitive) is no more diffuse than the s function: with an exponent of
     * 0.65 against 0.8 it outweighs the s function beyond about 2 bohr, has a node on the far side of each atom and a real
     * maximum beyond the node (z = +-4.398 bohr, N = 4e-6 each), which the complete search of the critical points (B48:
     * cp.seed_thinning is off by default) finds, and then the fixture has four attractors and not the two that these
     * checks are about. With 0.9 the search finds three points (two maxima and the bond point, Euler characteristic 1). */
    const double exponent[5] = {0.8, 0.9, 0.8, 0.9, 0.8};
    const double occupation[2] = {1.0, 1.0};
    const double p = asymmetric_channel ? -0.27 : -0.25;
    const double coefficients4[8] = {1.0, 0.25, 0.0, 0.0, 0.0, 0.0, 1.0, p};
    const double coefficients5[10] = {1.0, 0.25, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, p, 0.0};
    aim_wfn *wfn = aim_wfn_create_raw_prims(ghost ? 3 : 2, charges, xyz, ghost == 2 ? 5 : 4, center, NULL, powers, exponent, 2, occupation,
                                               ghost == 2 ? coefficients5 : coefficients4, NULL, 0, NULL, NULL, status);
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

static int load_fixture(const char *path, int asymmetric, int split_spin, int ghost, aim_wfn **out)
{
    int32_t st = 0;
    aim_wfn *source = make_fixture(asymmetric, split_spin, ghost, &st);
    CHECK(source != NULL && st == AIM_OK, "raw primitive fixture (%d)", (int)st);
    CHECK(aim_wfn_natoms(source) == (ghost ? 3 : 2), "the fixture has %d atoms", (int)aim_wfn_natoms(source));
    CHECK(aim_wfn_write_wfx3(source, path) == AIM_OK, "write the WFX fixture");
    aim_wfn_destroy(source);
    *out = aim_wfn_load_wfx(path, &st);
    CHECK(*out != NULL && st == AIM_OK, "reload the WFX fixture (%d)", (int)st);
    CHECK(aim_wfn_natoms(*out) == (ghost ? 3 : 2), "the reload has %d atoms", (int)aim_wfn_natoms(*out));
    if (ghost == 2) {
        /* the function on the ghost must survive the file: it is what makes the centre part of the geometry */
        int on_ghost = 0;
        const int32_t n_terms = (*out)->ao_term_off[(*out)->nao];
        for (int32_t t = 0; t < n_terms; ++t) {
            if (fabs((*out)->terms[t].center[2] - 18.897261259) < 1e-9) ++on_ghost;
        }
        CHECK(on_ghost == 1, "the reload has %d primitives on the centre that carries a function", on_ghost);
    }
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
    const int32_t free_planes = wfn->n_mirror_planes;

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
    aim_basin_flow_result free_flow[8];
    memcpy(free_flow, projected, sizeof(free_flow));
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

    /* 3. a zero-charge centre 10 A away that nothing sees: the certificate ignores it */
    if (load_fixture(path, 0, 0, 1, &wfn)) return 1;
    CHECK(wfn->n_bk_mirror_planes == 3, "with an inert centre the exact coordinate reflections are %d", (int)wfn->n_bk_mirror_planes);
    CHECK(wfn->n_mirror_planes == free_planes && aim_test_has_coordinate_plane(wfn->n_mirror_planes, &wfn->mirror_normals[0][0], wfn->mirror_cbar, 0) &&
              aim_test_has_coordinate_plane(wfn->n_mirror_planes, &wfn->mirror_normals[0][0], wfn->mirror_cbar, 1) &&
              aim_test_has_coordinate_plane(wfn->n_mirror_planes, &wfn->mirror_normals[0][0], wfn->mirror_cbar, 2),
          "with an inert centre the certified planes (%d) are not those of the fixture without it (%d) or lack a coordinate plane",
          (int)wfn->n_mirror_planes, (int)free_planes);
    if (aim_test_planes_are_symmetries(ctx, wfn, wfn->n_mirror_planes, &wfn->mirror_normals[0][0], wfn->mirror_cbar, "inert centre: certified")) return 1;
    printf("H-H with an inert centre: %d certified planes, %d exact coordinate reflections\n", (int)wfn->n_mirror_planes,
           (int)wfn->n_bk_mirror_planes);
    n_unique = -1;
    if (run_flow(ctx, wfn, 0, projected, &projected_report, &n_unique, "H-H with an inert centre")) return 1;
    if (run_flow(ctx, wfn, 1, reference, &reference_report, NULL, "H-H with an inert centre")) return 1;
    CHECK(projected_report.n_basins == 2 && reference_report.n_basins == 2 && n_unique == 1,
          "H-H with an inert centre: %d basins and %d representatives, the fixture without it has one", (int)projected_report.n_basins, (int)n_unique);
    if (aim_test_flows_agree(projected, reference, 2, "H-H with an inert centre")) return 1;
    if (aim_test_flows_agree(projected, free_flow, 2, "H-H with an inert centre against the fixture without it")) return 1;
    if (aim_test_fixed_plane_dipoles_vanish(wfn, projected, 2, "H-H with an inert centre")) return 1;
    CHECK(projected[0].n_streams < reference[0].n_streams + reference[1].n_streams, "the inert centre cost the symmetric flow its saving");
    aim_wfn_destroy(wfn);

    /* 4. the same centre carrying a basis function that no orbital uses: it is part of the declared geometry */
    if (load_fixture(path, 0, 0, 2, &wfn)) return 1;
    CHECK(wfn->n_bk_mirror_planes == 2 && aim_test_has_coordinate_plane(wfn->n_bk_mirror_planes, &wfn->bk_mirror_normals[0][0], wfn->bk_mirror_cbar, 0) &&
              aim_test_has_coordinate_plane(wfn->n_bk_mirror_planes, &wfn->bk_mirror_normals[0][0], wfn->bk_mirror_cbar, 1),
          "with a centre that carries a function the exact coordinate reflections are %d, not the x and y planes", (int)wfn->n_bk_mirror_planes);
    CHECK(wfn->n_mirror_planes >= 2 && aim_test_has_coordinate_plane(wfn->n_mirror_planes, &wfn->mirror_normals[0][0], wfn->mirror_cbar, 0) &&
              aim_test_has_coordinate_plane(wfn->n_mirror_planes, &wfn->mirror_normals[0][0], wfn->mirror_cbar, 1) &&
              !aim_test_has_coordinate_plane(wfn->n_mirror_planes, &wfn->mirror_normals[0][0], wfn->mirror_cbar, 2),
          "with a centre that carries a function the certified planes (%d) must be the planes through the axis and not the plane through the midpoint",
          (int)wfn->n_mirror_planes);
    CHECK(wfn->n_mirror_planes < free_planes, "the lower group has %d planes, the fixture without the centre %d", (int)wfn->n_mirror_planes, (int)free_planes);
    if (aim_test_planes_are_symmetries(ctx, wfn, wfn->n_mirror_planes, &wfn->mirror_normals[0][0], wfn->mirror_cbar, "centre with a function: certified")) return 1;
    {
        /* the density has the plane through the midpoint (the function is unused); the certificate does not list it because the
         * centre is part of the declared geometry, not because it fails */
        const double z_normal[3] = {0.0, 0.0, 1.0}, origin[3] = {0.0, 0.0, 0.0};
        if (aim_test_planes_are_symmetries(ctx, wfn, 1, z_normal, origin, "centre with a function: the plane through the midpoint")) return 1;
    }
    printf("H-H with a centre that carries a function: %d certified planes, %d exact coordinate reflections\n", (int)wfn->n_mirror_planes,
           (int)wfn->n_bk_mirror_planes);
    n_unique = -1;
    if (run_flow(ctx, wfn, 0, projected, &projected_report, &n_unique, "H-H with a centre that carries a function")) return 1;
    if (run_flow(ctx, wfn, 1, reference, &reference_report, NULL, "H-H with a centre that carries a function")) return 1;
    CHECK(projected_report.n_basins == 2 && reference_report.n_basins == 2 && n_unique == 2,
          "H-H with a centre that carries a function: %d basins and %d representatives, the lower group has two", (int)projected_report.n_basins, (int)n_unique);
    if (aim_test_flows_agree(projected, reference, 2, "H-H with a centre that carries a function")) return 1;
    if (aim_test_flows_agree(projected, free_flow, 2, "H-H with a centre that carries a function against the fixture without it")) return 1;
    if (aim_test_fixed_plane_dipoles_vanish(wfn, projected, 2, "H-H with a centre that carries a function")) return 1;
    aim_wfn_destroy(wfn);

    aim_ctx_destroy(ctx);
    (void)remove(path);
    puts("PASS: certified reflections of the flow, and the C1 comparison");
    return 0;
}
