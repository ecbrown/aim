/*
 * test_scene_gradflow.c -- dense three-dimensional, monotone and symmetry-equivariant scene paths.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_internal.h"
#include "aim.h"

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CHECK(c, ...) \
    do { if (!(c)) { fprintf(stderr, "FAIL: " __VA_ARGS__); fputc('\n', stderr); return 1; } } while (0)

static double distance3(const double a[3], const double b[3])
{
    return hypot(hypot(a[0] - b[0], a[1] - b[1]), a[2] - b[2]);
}

static aim_ctx *new_context(void)
{
    return aim_ctx_create(AIM_EXEC_SERIAL, 1);
}

static aim_wfn *make_o2_density(void)
{
    const double z[2] = {8.0, 8.0};
    const double xyz[6] = {0.0, 0.0, -1.14, 0.0, 0.0, 1.14};
    const int32_t center[2] = {0, 1};
    const int32_t lxyz[6] = {0, 0, 0, 0, 0, 0};
    const double exponent[2] = {0.8, 0.8};
    const double occupation[2] = {1.0, 1.0};
    const double coeff = pow(1.6 / 3.14159265358979323846, 0.75);
    const double mo_coeff[4] = {coeff, 0.0, 0.0, coeff};
    double ortho = 0.0;
    int32_t repaired = 0, status = AIM_OK;
    aim_wfn *w = aim_wfn_create_raw_prims(2, z, xyz, 2, center, NULL, lxyz, exponent,
                                          2, occupation, mo_coeff, NULL, 0,
                                          &ortho, &repaired, &status);
    return status == AIM_OK ? w : NULL;
}

static int density_descends(aim_ctx *ctx, const aim_wfn *wfn, const aim_scene *scene, const char *name)
{
    CHECK(scene->n_lines > 0 && scene->total_line_pts > 0, "%s: no scene paths", name);
    double *rho = (double *)malloc((size_t)scene->total_line_pts * sizeof(*rho));
    CHECK(rho != NULL, "%s: density allocation", name);
    const int32_t rc = aim_eval_density_batch(ctx, wfn, scene->total_line_pts, scene->line_pts_xyz,
                                              0, 0, rho, NULL, NULL, NULL, NULL, NULL);
    CHECK(rc == AIM_OK, "%s: density evaluation status %d", name, (int)rc);
    double worst_rise = 0.0;
    for (int32_t i = 0; i < scene->n_lines; ++i) {
        const aim_scene_polyline *line = &scene->lines[i];
        CHECK(line->kind == AIM_SCENE_LINE_GRAD_FLOW && line->n_pts >= 3,
              "%s: gradient line %d has kind %d and %d points", name, (int)i, (int)line->kind, (int)line->n_pts);
        const double first = rho[line->pt_offset];
        const double last = rho[line->pt_offset + line->n_pts - 1];
        CHECK(last < first, "%s: line %d did not descend overall (%.16g -> %.16g)", name, (int)i, first, last);
        for (int32_t k = 1; k < line->n_pts; ++k) {
            const double before = rho[line->pt_offset + k - 1];
            const double after = rho[line->pt_offset + k];
            const double rise = after - before;
            if (rise > worst_rise) worst_rise = rise;
            CHECK(rise <= 64.0 * DBL_EPSILON * fmax(1.0, before),
                  "%s: rho rises on line %d segment %d (%.16g -> %.16g)", name, (int)i, (int)k, before, after);
        }
    }
    printf("%s: %d dense lines, maximum rho rise %.3e\n", name, (int)scene->n_lines, worst_rise);
    free(rho);
    return 0;
}

static int equivariant_lines(const aim_scene *scene, const aim_sym_group *grp, const char *name)
{
    int32_t max_pts = 0;
    for (int32_t i = 0; i < scene->n_lines; ++i) if (scene->lines[i].n_pts > max_pts) max_pts = scene->lines[i].n_pts;
    double *image = (double *)malloc((size_t)(max_pts > 0 ? max_pts : 1) * 3u * sizeof(double));
    CHECK(image != NULL, "%s: symmetry path allocation", name);
    double worst = 0.0;
    int found_quarter_turn = 0;
    for (int32_t g = 0; g < grp->n_ops; ++g) {
        const aim_sym_op *op = &grp->ops[g];
        if (fabs(op->R[0]) < 1e-8 && fabs(op->R[1] + 1.0) < 1e-8 &&
            fabs(op->R[3] - 1.0) < 1e-8 && fabs(op->R[4]) < 1e-8 && fabs(op->R[8] - 1.0) < 1e-8) {
            found_quarter_turn = 1;
        }
        for (int32_t i = 0; i < scene->n_lines; ++i) {
            const aim_scene_polyline *line = &scene->lines[i];
            int32_t target_atom = line->atom_a;
            if (line->atom_a >= 0) {
                CHECK(op->atom_perm != NULL && line->atom_a < grp->n_atoms,
                      "%s: operation %d lacks the atom map", name, (int)g);
                target_atom = op->atom_perm[line->atom_a];
            }
            const double *pts = scene->line_pts_xyz + 3 * (size_t)line->pt_offset;
            int32_t best = -1;
            double best_start = INFINITY;
            for (int32_t j = 0; j < scene->n_lines; ++j) {
                const aim_scene_polyline *candidate = &scene->lines[j];
                if (candidate->kind != line->kind || candidate->atom_a != target_atom || candidate->n_pts != line->n_pts) continue;
                const double *q = scene->line_pts_xyz + 3 * (size_t)candidate->pt_offset;
                double start_img[3];
                aim_sym_apply_point(op, grp->com, pts, start_img);
                const double d = distance3(start_img, q);
                if (d < best_start) { best_start = d; best = j; }
            }
            CHECK(best >= 0 && best_start <= 1e-7,
                  "%s: operation %d has no seed image for line %d (distance %.3e)", name, (int)g, (int)i, best_start);
            const double *q = scene->line_pts_xyz + 3 * (size_t)scene->lines[best].pt_offset;
            for (int32_t k = 0; k < line->n_pts; ++k) {
                aim_sym_apply_point(op, grp->com, pts + 3 * k, image + 3 * k);
                const double d = distance3(image + 3 * k, q + 3 * k);
                if (d > worst) worst = d;
            }
            CHECK(worst <= 1e-5, "%s: operation %d path defect is %.3e", name, (int)g, worst);
        }
    }
    if (strcmp(name, "O2 axial") == 0) CHECK(found_quarter_turn, "O2 certified group has no 90-degree rotation");
    printf("%s: %d certified operations, worst pointwise line defect %.3e\n", name, (int)grp->n_ops, worst);
    free(image);
    return 0;
}

static void water_rotate_translate(const double local[3], double xyz[3])
{
    const double ax = 0.41, ay = -0.73, az = 1.02;
    const double cx = cos(ax), sx = sin(ax);
    const double cy = cos(ay), sy = sin(ay);
    const double cz = cos(az), sz = sin(az);
    const double rx[3] = {local[0], cx * local[1] - sx * local[2], sx * local[1] + cx * local[2]};
    const double ry[3] = {cy * rx[0] + sy * rx[2], rx[1], -sy * rx[0] + cy * rx[2]};
    xyz[0] = cz * ry[0] - sz * ry[1] + 2.7;
    xyz[1] = sz * ry[0] + cz * ry[1] - 1.4;
    xyz[2] = ry[2] + 0.8;
}

static int bent_hydride_svg_orientation_case(double center_z)
{
    double z[3] = {center_z, 1.0, 1.0};
    const double local[9] = {0.0, 0.0, 0.0, -1.1, -0.8, 0.0, 1.1, -0.8, 0.0};
    double xyz[9];
    for (int32_t atom = 0; atom < 3; ++atom)
        water_rotate_translate(local + 3 * atom, xyz + 3 * atom);

    aim_scene scene;
    memset(&scene, 0, sizeof(scene));
    scene.eval_mode = AIM_DF_MODE_EXACT;
    scene.n_atoms = 3;
    scene.atom_Z = z;
    scene.atom_xyz = xyz;
    (void)snprintf(scene.title, sizeof(scene.title), "Arbitrarily oriented bent hydride Z=%.0f", center_z);
    for (int axis = 0; axis < 3; ++axis) {
        scene.bounds_min[axis] = DBL_MAX;
        scene.bounds_max[axis] = -DBL_MAX;
        for (int32_t atom = 0; atom < 3; ++atom) {
            const double value = xyz[3 * atom + axis];
            scene.bounds_min[axis] = fmin(scene.bounds_min[axis], value);
            scene.bounds_max[axis] = fmax(scene.bounds_max[axis], value);
        }
    }

    const char *svg_path = "test_scene_gradflow_hydride_orientation.svg";
    if (aim_scene_export_svg(&scene, svg_path) != AIM_OK) {
        (void)remove(svg_path);
        fprintf(stderr, "FAIL: bent hydride Z=%.0f orientation SVG export\n", center_z);
        return 1;
    }
    FILE *fp = fopen(svg_path, "rb");
    if (!fp) {
        (void)remove(svg_path);
        fprintf(stderr, "FAIL: bent hydride Z=%.0f orientation SVG open\n", center_z);
        return 1;
    }
    double x[3] = {0.0, 0.0, 0.0}, y[3] = {0.0, 0.0, 0.0};
    int32_t n_atoms = 0, parse_failed = 0;
    char line[2048];
    while (fgets(line, sizeof(line), fp)) {
        if (n_atoms >= 3 || !strstr(line, "<circle cx=\"")) continue;
        if (sscanf(line, "<circle cx=\"%lf\" cy=\"%lf\"", &x[n_atoms], &y[n_atoms]) != 2) {
            parse_failed = 1;
            break;
        }
        ++n_atoms;
    }
    if (fclose(fp) != 0) parse_failed = 1;
    (void)remove(svg_path);
    if (parse_failed || n_atoms != 3 || fabs(x[0] - 260.0) > 1e-10 ||
        fabs(x[1] - x[0]) < 1e-6 || fabs(x[2] - x[0]) < 1e-6 ||
        fabs(x[1] + x[2] - 2.0 * x[0]) > 1e-9 || fabs(y[1] - y[2]) > 1e-9 ||
        !(y[0] < y[1] && y[0] < y[2])) {
        fprintf(stderr, "FAIL: upright bent hydride Z=%.0f SVG (atoms=%d center=(%.12g,%.12g) H=(%.12g,%.12g),(%.12g,%.12g))\n",
                center_z, (int)n_atoms, x[0], y[0], x[1], y[1], x[2], y[2]);
        return 1;
    }
    printf("Bent hydride Z=%.0f SVG: center aligned; hydrogen atoms level below after rigid rotation\n", center_z);
    return 0;
}

static int o2_case(void)
{
    aim_ctx *ctx = new_context();
    aim_wfn *wfn = make_o2_density();
    CHECK(ctx && wfn, "O2: context or density construction");
    aim_sym_group grp;
    memset(&grp, 0, sizeof(grp));
    CHECK(aim_sym_get_wfn(ctx, wfn, &grp) == AIM_OK, "O2: symmetry certificate");
    CHECK(grp.is_linear && grp.is_axial_exact && grp.is_centrosym && !strcmp(grp.schoenflies, "Dinfh") && grp.n_ops == 32,
          "O2: expected certified Dinfh with 32 finite operations, got %s/%d axial=%d",
          grp.schoenflies, (int)grp.n_ops, (int)grp.is_axial_exact);
    aim_scene scene;
    memset(&scene, 0, sizeof(scene));
    CHECK(aim_scene_build(ctx, wfn, "O2 axial", AIM_SCENE_INCLUDE_GRADFLOW, &scene) == AIM_OK,
          "O2: scene build");
    CHECK(density_descends(ctx, wfn, &scene, "O2 axial") == 0, "O2: monotone density paths");
    CHECK(equivariant_lines(&scene, &grp, "O2 axial") == 0, "O2: equivariant path set");
    aim_scene_free(&scene);
    aim_sym_group_free(&grp);
    aim_wfn_destroy(wfn);
    aim_ctx_destroy(ctx);
    return 0;
}

static int water_case(void)
{
    const double z[3] = {8.0, 1.0, 1.0};
    const double xyz[9] = {0.0, 0.0, 0.2217, 0.0, 1.4309, -0.8867, 0.0, -1.4309, -0.8867};
    aim_ctx *ctx = new_context();
    double energy = 0.0;
    aim_wfn *wfn = ctx ? aim_wfn_from_geometry(ctx, 3, z, xyz, 0, 1, &energy) : NULL;
    CHECK(ctx && wfn, "water: native density construction");
    aim_sym_group grp;
    memset(&grp, 0, sizeof(grp));
    CHECK(aim_sym_get_wfn(ctx, wfn, &grp) == AIM_OK, "water: symmetry certificate");
    aim_scene scene;
    memset(&scene, 0, sizeof(scene));
    CHECK(aim_scene_build(ctx, wfn, "Water gradient lines", AIM_SCENE_INCLUDE_GRADFLOW, &scene) == AIM_OK,
          "water: scene build");
    CHECK(density_descends(ctx, wfn, &scene, "water") == 0, "water: monotone density paths");
    CHECK(equivariant_lines(&scene, &grp, "water") == 0, "water: equivariant path set");
    double h0[3] = {xyz[3] - xyz[0], xyz[4] - xyz[1], xyz[5] - xyz[2]};
    double h1[3] = {xyz[6] - xyz[0], xyz[7] - xyz[1], xyz[8] - xyz[2]};
    double normal[3] = {h0[1] * h1[2] - h0[2] * h1[1],
                        h0[2] * h1[0] - h0[0] * h1[2],
                        h0[0] * h1[1] - h0[1] * h1[0]};
    const double norm = hypot(hypot(normal[0], normal[1]), normal[2]);
    for (int k = 0; k < 3; ++k) normal[k] /= norm;
    int positive = 0, negative = 0;
    for (int32_t i = 0; i < scene.n_lines; ++i) {
        const aim_scene_polyline *line = &scene.lines[i];
        const double *p = scene.line_pts_xyz + 3 * (size_t)line->pt_offset;
        const double d = (p[0] - xyz[0]) * normal[0] + (p[1] - xyz[1]) * normal[1] + (p[2] - xyz[2]) * normal[2];
        if (d > 0.04) positive = 1;
        if (d < -0.04) negative = 1;
    }
    CHECK(positive && negative, "water: no lines start on both sides of the molecular plane");
    printf("water: gradient lines leave the molecular plane in both directions\n");
    aim_scene_free(&scene);
    aim_sym_group_free(&grp);
    aim_wfn_destroy(wfn);
    aim_ctx_destroy(ctx);
    return 0;
}

/* The presentation fan (scene.flow_directions, scene.flow_rings = 0): around the oxygen of water, the in-plane lines
 * leave at the multiples of pi/36 from the certified C2 axis, so the rays at 0, 30, 45, 60 and 90 degrees from that
 * axis exist exactly. Water has no ring critical point, so every in-plane line is a fan line; the O-H directions
 * are drawn by the bond paths, not by gradient lines. */
static int fan_case(void)
{
    const double z[3] = {8.0, 1.0, 1.0};
    const double xyz[9] = {0.0, 0.0, 0.2217, 0.0, 1.4309, -0.8867, 0.0, -1.4309, -0.8867};
    const double pi = 3.14159265358979323846;
    aim_ctx *ctx = new_context();
    double energy = 0.0;
    aim_wfn *wfn = ctx ? aim_wfn_from_geometry(ctx, 3, z, xyz, 0, 1, &energy) : NULL;
    CHECK(ctx && wfn, "fan: native density construction");
    CHECK(aim_ctx_set_param_i64(ctx, "scene.flow_rings", 0) == AIM_OK &&
          aim_ctx_set_param_i64(ctx, "scene.flow_directions", 72) == AIM_OK, "fan: set the fan parameters");
    aim_scene scene;
    memset(&scene, 0, sizeof(scene));
    CHECK(aim_scene_build(ctx, wfn, "Water fan", AIM_SCENE_INCLUDE_GRADFLOW, &scene) == AIM_OK, "fan: scene build");
    /* The C2 axis of this geometry is z; the molecular plane is yz, so the in-plane angle is atan2(y, z). */
    int32_t n_o = 0, n_off_fan = 0, hit[5] = {0, 0, 0, 0, 0};
    const double wanted[5] = {0.0, pi / 6.0, pi / 4.0, pi / 3.0, pi / 2.0};
    const double step = 2.0 * pi / 72.0;
    for (int32_t i = 0; i < scene.n_lines; ++i) {
        const aim_scene_polyline *line = &scene.lines[i];
        if (line->kind != AIM_SCENE_LINE_GRAD_FLOW || line->n_pts < 2) continue;
        const double *p0 = scene.line_pts_xyz + 3 * (size_t)line->pt_offset;
        const double d[3] = {p0[0] - xyz[0], p0[1] - xyz[1], p0[2] - xyz[2]};
        const double r = hypot(hypot(d[0], d[1]), d[2]);
        if (!(r < 0.6) || fabs(d[0]) > 1e-9 * fmax(1.0, r)) continue; /* in-plane lines that start at the oxygen */
        ++n_o;
        double ang = atan2(d[1], d[2]);
        double off = fmod(ang, step);
        if (off < 0.0) off += step;
        /* The stored polyline starts one integration step out from the exact seed, so allow 2e-4 rad. */
        if (off > 2e-4 && step - off > 2e-4) {
            /* Water has no ring critical point, so no line may leave the fan. */
            CHECK(0, "fan: a line leaves the oxygen at %.6f rad, off the pi/36 fan", ang);
            ++n_off_fan;
        }
        for (int k = 0; k < 5; ++k) {
            double dk = fabs(fabs(ang) - wanted[k]);
            if (dk < 2e-4) hit[k] = 1;
        }
    }
    CHECK(n_o >= 72, "fan: %d in-plane lines leave the oxygen, expected at least 72", (int)n_o);
    for (int k = 0; k < 5; ++k)
        CHECK(hit[k], "fan: no ray at %.0f degrees from the C2 axis", wanted[k] * 180.0 / pi);
    printf("fan: %d in-plane lines at the oxygen, rays at 0/30/45/60/90 degrees from C2, %d off-fan lines\n",
           (int)n_o, (int)n_off_fan);
    aim_scene_free(&scene);
    aim_wfn_destroy(wfn);
    aim_ctx_destroy(ctx);
    return 0;
}

int main(void)
{
    if (bent_hydride_svg_orientation_case(8.0) || bent_hydride_svg_orientation_case(16.0)) return 1;
    if (o2_case()) return 1;
    if (fan_case()) return 1;
    return water_case();
}
