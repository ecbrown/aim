/*
 * aim_test_planes.h - checks of the certified mirror planes of a wavefunction and of the flow that uses them.
 *
 * The certified planes are a property of the state and not a count: a molecule on an axis has a plane at every azimuth,
 * and the shared symmetry certificate lists each of them. A test asserts what a plane is (a symmetry of the density, a
 * plane whose normal no dipole of a basin on it has a component along) and which planes must be there, not how many.
 * Include after aim_internal.h.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#ifndef AIM_TEST_PLANES_H
#define AIM_TEST_PLANES_H

#include <math.h>
#include <stdio.h>

#define AIM_PLANES_CHECK(c, ...)                                                                                   \
    do {                                                                                                           \
        if (!(c)) {                                                                                                \
            fprintf(stderr, "FAIL: " __VA_ARGS__);                                                               \
            fputc('\n', stderr);                                                                                  \
            return 1;                                                                                             \
        }                                                                                                          \
    } while (0)

/* a plane of the list (r - c) . n = 0 with the normal along a coordinate axis, through the origin of that axis */
static inline int aim_test_has_coordinate_plane(int n_planes, const double *normals, const double cbar[3], int axis)
{
    for (int m = 0; m < n_planes; ++m) {
        const double *n = normals + 3 * m;
        int along = fabs(fabs(n[axis]) - 1.0) < 1e-9;
        for (int k = 0; k < 3; ++k) {
            if (k != axis && fabs(n[k]) > 1e-9) along = 0;
        }
        if (along && fabs(cbar[axis]) < 1e-9) return 1;
    }
    return 0;
}

/* every plane of the list is a symmetry of the density: rho(x) = rho(x - 2 ((x - c) . n) n) at points in general position */
static inline int aim_test_planes_are_symmetries(aim_ctx *ctx, const aim_wfn *wfn, int n_planes, const double *normals, const double cbar[3],
                                 const char *what)
{
    static const double probe[8][3] = {{0.31, -0.47, 0.83}, {1.7, 0.9, -1.3},  {-0.8, 2.2, 2.9}, {0.2, 0.1, -4.1},
                                       {3.3, -1.1, 0.4},    {-2.5, -1.9, 1.1}, {0.6, 0.7, 5.2},  {-1.2, 0.35, -0.6}};
    /* the probes surround the nuclei that carry charge, whatever the point that the planes pass through */
    double base[3] = {0.0, 0.0, 0.0};
    int32_t n_charged = 0;
    for (int32_t a = 0; a < wfn->n_atoms; ++a) {
        if (wfn->atomic_Z[a] == 0.0) continue;
        for (int k = 0; k < 3; ++k) base[k] += wfn->atom_xyz[3 * (size_t)a + (size_t)k];
        ++n_charged;
    }
    for (int k = 0; k < 3 && n_charged > 0; ++k) base[k] /= (double)n_charged;
    for (int m = 0; m < n_planes; ++m) {
        const double *n = normals + 3 * m;
        const double len = sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
        AIM_PLANES_CHECK(fabs(len - 1.0) < 1e-12, "%s plane %d: the normal has length %.17g", what, m, len);
        double pts[16][3];
        for (int q = 0; q < 8; ++q) {
            double d = 0.0;
            for (int k = 0; k < 3; ++k) {
                pts[2 * q][k] = base[k] + probe[q][k];
                d += (pts[2 * q][k] - cbar[k]) * n[k];
            }
            for (int k = 0; k < 3; ++k) pts[2 * q + 1][k] = pts[2 * q][k] - 2.0 * d * n[k];
        }
        double rho[16];
        AIM_PLANES_CHECK(aim_eval_density_batch(ctx, wfn, 16, &pts[0][0], 0, 0, rho, NULL, NULL, NULL, NULL, NULL) == AIM_OK,
              "%s plane %d: density at the probes", what, m);
        /* the density is a sum of squares, so a symmetric pair agrees in relative terms even in the tail; some probe must also
         * lie where the density is not negligible, or the comparison says nothing */
        double rho_max = 0.0;
        for (int q = 0; q < 8; ++q) {
            AIM_PLANES_CHECK(rho[2 * q] > 0.0 && fabs(rho[2 * q] - rho[2 * q + 1]) <= 1e-11 * rho[2 * q],
                  "%s plane %d (normal %.6f %.6f %.6f) is not a symmetry of the density: rho %.17g and %.17g at probe %d", what, m,
                  n[0], n[1], n[2], rho[2 * q], rho[2 * q + 1], q);
            if (rho[2 * q] > rho_max) rho_max = rho[2 * q];
        }
        AIM_PLANES_CHECK(rho_max > 1e-6, "%s plane %d: the probes see a density of at most %.3e, too little to test the plane", what, m, rho_max);
    }
    return 0;
}

/* the component of the dipole of a basin along the normal of every certified plane that contains its nucleus is zero */
static inline int aim_test_fixed_plane_dipoles_vanish(const aim_wfn *wfn, const aim_basin_flow_result *res, int32_t n_basins, const char *what)
{
    for (int32_t b = 0; b < n_basins; ++b) {
        if (res[b].atom_index < 0 || res[b].atom_index >= wfn->n_atoms) continue; /* a maximum that is no nucleus */
        const double *nuc = &wfn->atom_xyz[3 * (size_t)res[b].atom_index];
        for (int m = 0; m < wfn->n_mirror_planes; ++m) {
            const double *n = wfn->mirror_normals[m];
            const double off = (nuc[0] - wfn->mirror_cbar[0]) * n[0] + (nuc[1] - wfn->mirror_cbar[1]) * n[1] +
                               (nuc[2] - wfn->mirror_cbar[2]) * n[2];
            if (fabs(off) > 1e-9) continue;
            const double along = res[b].dipole[0] * n[0] + res[b].dipole[1] * n[1] + res[b].dipole[2] * n[2];
            AIM_PLANES_CHECK(fabs(along) <= 1e-14, "%s basin %d: the dipole has %.3e along the normal (%.6f %.6f %.6f) of a certified plane through its nucleus",
                  what, (int)b, along, n[0], n[1], n[2]);
        }
    }
    return 0;
}

/* the results of the flow with the symmetry and without agree within the error estimates that the two report */
static inline int aim_test_flows_agree(const aim_basin_flow_result *a, const aim_basin_flow_result *b, int32_t n_basins, const char *what)
{
    for (int32_t i = 0; i < n_basins; ++i) {
        const double va[6] = {a[i].N, a[i].dipole[0], a[i].dipole[1], a[i].dipole[2], a[i].G, a[i].K};
        const double vb[6] = {b[i].N, b[i].dipole[0], b[i].dipole[1], b[i].dipole[2], b[i].G, b[i].K};
        static const char *const name[6] = {"N", "dipole x", "dipole y", "dipole z", "G", "K"};
        for (int m = 0; m < 6; ++m) {
            const double allowed = 2.0 * (a[i].estimated_error[m] + b[i].estimated_error[m]) + 1e-9 * (1.0 + fabs(vb[m]));
            AIM_PLANES_CHECK(fabs(va[m] - vb[m]) <= allowed, "%s basin %d: %s is %.12f with the symmetry and %.12f without; the two error estimates %.3e and %.3e",
                  what, (int)i, name[m], va[m], vb[m], a[i].estimated_error[m], b[i].estimated_error[m]);
        }
    }
    return 0;
}

#endif
