/*
 * test_flow_wedge.c -- the wedge of the stabilizer of a site in the basin flow, for any orientation of the molecule.
 *
 * The flow integrates each atomic basin over the directions of a chart (t, phi) of the sphere about its attractor. The
 * stabilizer H of the attractor in the point group (rotations, mirror planes at any angle, the inversion, the
 * rotoreflections) leaves the integrand invariant, so a fundamental domain of H -- a rectangle of the chart: z from -1 to
 * 0 or 1, phi from 0 to 2 pi / n -- carries all the information and its integrals count |H| times. The scalar properties
 * are then those of the whole sphere; the dipole is projected on the subspace the stabilizer leaves invariant.
 *
 *   1. the geometry of the wedge on 27 point groups (from Ci to Ih, and the two linear groups), each aligned with the
 *      axes and rigidly rotated: the operations of the wedge tile the sphere, every direction has exactly one image in
 *      the wedge; the fold is that of the group and the same in both orientations; the projector is idempotent with
 *      the trace of the group average; the lines through the directions of the neighbours are cut.
 *      The quadrature rule of the wedge (a product of Gauss-Legendre nodes in z and midpoints in phi, the Becke fallback's
 *      angular rule in the cell of a site with a stabilizer) integrates every monomial of the laboratory frame up to its
 *      degree exactly when its nodes are summed over the images, for both of the two rules that estimate its error.
 *   2. the proof at run time: streams launched along the images of a direction under the operations of a wedge carry the
 *      same radial integrals when the density has the symmetry and differ when it does not (water with one hydrogen
 *      moved in its plane under the symmetric frame); the operations that disagree are flagged and the subgroup that
 *      remains is used. The retained representatives agree with the small C1 comparator, and the global closure
 *      gate refuses the deliberately invalid site assignment.
 *   3. full C1 parity for water / N2 / methane, aligned and rigidly rotated (N2: the symmetric state, asked for by name: in the
 *      compact built-in basis its cylindrical RHF state is a saddle and the lowest state breaks the group); auto-certified group and representative counts
 *      for ethane / benzene, with scalar observables and dipoles covariant under rigid rotation. Every flow checks electron
 *      population closure; the stabilizer-forbidden dipoles vanish, and aligned / rotated runs use the same representative
 *      count. Small C1 comparisons also check similar stream counts; larger cases report the work of each adaptive refinement.
 *
 *   4. the Becke partition (the fallback of the flow, and its route for a density-fitted cartoon): the cell of each
 *      representative site is integrated on the wedge of its stabilizer and carried onto the sphere of every site of its
 *      orbit; the cartoon of N2, aligned and rigidly rotated, gives the populations and dipoles of --symmetry off within
 *      twice the reported errors, from one cell and a wedge of 1/16 of its sphere.
 *
 * The test calls internal functions, so it links the static library and has no hosted twin.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_internal.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define CHECK(c, ...) \
    do { if (!(c)) { fprintf(stderr, "FAIL: " __VA_ARGS__); fputc('\n', stderr); return 1; } } while (0)

#define PI 3.14159265358979323846
#define ANG AIM_ANGSTROM_TO_BOHR

/* a rigid rotation (the same for every molecule): Euler angles 0.37, 0.61, 0.23 */
static void rotation(double R[9])
{
    const double a = 0.37, b = 0.61, c = 0.23;
    const double ca = cos(a), sa = sin(a), cb = cos(b), sb = sin(b), cc = cos(c), sc = sin(c);
    const double m[9] = {ca * cb, ca * sb * sc - sa * cc, ca * sb * cc + sa * sc,
                         sa * cb, sa * sb * sc + ca * cc, sa * sb * cc - ca * sc,
                         -sb,     cb * sc,                cb * cc};
    memcpy(R, m, sizeof(m));
}

static void rotate_points(int32_t n, double *xyz, const double R[9])
{
    for (int32_t i = 0; i < n; ++i) {
        const double x = xyz[3 * i], y = xyz[3 * i + 1], z = xyz[3 * i + 2];
        xyz[3 * i] = R[0] * x + R[1] * y + R[2] * z;
        xyz[3 * i + 1] = R[3] * x + R[4] * y + R[5] * z;
        xyz[3 * i + 2] = R[6] * x + R[7] * y + R[8] * z;
    }
}

/* --- 1. the point groups ------------------------------------------------------------------------------------------ */

#define MAXP 64
typedef struct pset {
    int32_t n;
    double Z[MAXP];
    double xyz[3 * MAXP];
} pset;

static void put(pset *p, double z, double x, double y, double zz)
{
    p->Z[p->n] = z;
    p->xyz[3 * p->n + 0] = x;
    p->xyz[3 * p->n + 1] = y;
    p->xyz[3 * p->n + 2] = zz;
    ++p->n;
}

/* an atom of charge z and its images about the z axis: n_fold rotations by 2 pi / n_fold from the angle a0 */
static void ring(pset *p, double z, int n_fold, double r, double h, double a0)
{
    for (int k = 0; k < n_fold; ++k) {
        const double a = a0 + 2.0 * PI * (double)k / (double)n_fold;
        put(p, z, r * cos(a), r * sin(a), h);
    }
}

static int build_group(pset *p, const char *name)
{
    memset(p, 0, sizeof(*p));
    if (!strcmp(name, "Ci")) {
        put(p, 2.0, 0.0, 0.0, 0.0);
        put(p, 1.0, 1.2, 0.5, 0.3);   put(p, 1.0, -1.2, -0.5, -0.3);
        put(p, 1.0, 0.7, -1.1, 0.9);  put(p, 1.0, -0.7, 1.1, -0.9);
        put(p, 1.0, -0.5, 0.3, 1.6);  put(p, 1.0, 0.5, -0.3, -1.6);
    } else if (!strcmp(name, "Cs")) {
        put(p, 8.0, 0.0, 0.0, 0.0); put(p, 1.0, 1.8, 0.2, 0.0); put(p, 17.0, -1.0, 3.2, 0.0);
    } else if (!strcmp(name, "C2")) {
        put(p, 8.0, 1.38, 0.0, 0.0); put(p, 8.0, -1.38, 0.0, 0.0);
        put(p, 1.0, 1.65, 1.25, 1.2); put(p, 1.0, -1.65, -1.25, 1.2);
    } else if (!strcmp(name, "C2v")) {
        put(p, 8.0, 0.0, 0.0, 0.22); put(p, 1.0, 1.43, 0.0, -0.89); put(p, 1.0, -1.43, 0.0, -0.89);
    } else if (!strcmp(name, "C2h")) {
        put(p, 6.0, 1.26, 0.0, 0.0); put(p, 6.0, -1.26, 0.0, 0.0);
        put(p, 9.0, 2.4, 2.1, 0.0);  put(p, 9.0, -2.4, -2.1, 0.0);
    } else if (!strcmp(name, "C3v")) {
        put(p, 7.0, 0.0, 0.0, 0.3); ring(p, 1.0, 3, 1.77, -0.4, 0.0);
    } else if (!strcmp(name, "C4v")) {
        put(p, 16.0, 0.0, 0.0, 1.5); ring(p, 9.0, 4, 2.9, 0.0, 0.0);
    } else if (!strcmp(name, "C3h")) {
        ring(p, 1.0, 3, 1.9, 0.9, 0.0); ring(p, 1.0, 3, 1.9, -0.9, 0.0); ring(p, 9.0, 3, 2.5, 0.0, 0.35);
    } else if (!strcmp(name, "S4")) {
        const double q[2][3] = {{1.7, 0.5, 0.9}, {0.8, 1.9, 0.4}};
        for (int i = 0; i < 2; ++i) {
            put(p, 1.0, q[i][0], q[i][1], q[i][2]);   put(p, 1.0, -q[i][1], q[i][0], -q[i][2]);
            put(p, 1.0, -q[i][0], -q[i][1], q[i][2]); put(p, 1.0, q[i][1], -q[i][0], -q[i][2]);
        }
    } else if (!strcmp(name, "S6")) {
        ring(p, 1.0, 3, 1.8, 0.9, 0.2);
        ring(p, 1.0, 3, 2.4, 0.3, 1.0);
        for (int k = 0; k < 6; ++k) put(p, 1.0, -p->xyz[3 * k], -p->xyz[3 * k + 1], -p->xyz[3 * k + 2]);
    } else if (!strcmp(name, "D2")) {
        put(p, 1.0, 1.7, 0.5, 0.9);  put(p, 1.0, -1.7, -0.5, 0.9);
        put(p, 1.0, -1.7, 0.5, -0.9); put(p, 1.0, 1.7, -0.5, -0.9);
    } else if (!strcmp(name, "D3")) {
        ring(p, 1.0, 3, 1.8, 0.9, 0.2);
        for (int k = 0; k < 3; ++k) put(p, 1.0, p->xyz[3 * k], -p->xyz[3 * k + 1], -p->xyz[3 * k + 2]);
    } else if (!strcmp(name, "D2d")) {
        put(p, 6.0, 0.0, 0.0, 0.0); put(p, 6.0, 0.0, 0.0, 2.5); put(p, 6.0, 0.0, 0.0, -2.5);
        put(p, 1.0, 1.75, 0.0, 3.6);  put(p, 1.0, -1.75, 0.0, 3.6);
        put(p, 1.0, 0.0, 1.75, -3.6); put(p, 1.0, 0.0, -1.75, -3.6);
    } else if (!strcmp(name, "D2h")) {
        put(p, 6.0, 1.26, 0.0, 0.0); put(p, 6.0, -1.26, 0.0, 0.0);
        put(p, 1.0, 2.33, 1.74, 0.0); put(p, 1.0, 2.33, -1.74, 0.0);
        put(p, 1.0, -2.33, 1.74, 0.0); put(p, 1.0, -2.33, -1.74, 0.0);
    } else if (!strcmp(name, "D3h")) {
        put(p, 5.0, 0.0, 0.0, 0.0); ring(p, 9.0, 3, 2.6, 0.0, 0.0);
    } else if (!strcmp(name, "D3d")) {
        put(p, 6.0, 0.0, 0.0, 1.45); put(p, 6.0, 0.0, 0.0, -1.45);
        ring(p, 1.0, 3, 1.95, 2.15, 0.0); ring(p, 1.0, 3, 1.95, -2.15, PI / 3.0);
    } else if (!strcmp(name, "D4h")) {
        put(p, 54.0, 0.0, 0.0, 0.0); ring(p, 9.0, 4, 3.1, 0.0, 0.0);
    } else if (!strcmp(name, "D4d")) {
        ring(p, 1.0, 4, 2.0, 0.9, 0.0); ring(p, 1.0, 4, 2.0, -0.9, PI / 4.0);
    } else if (!strcmp(name, "D5d")) {
        ring(p, 6.0, 5, 2.3, 1.6, 0.0); ring(p, 6.0, 5, 2.3, -1.6, PI / 5.0);
    } else if (!strcmp(name, "D6h")) {
        ring(p, 6.0, 6, 2.64, 0.0, 0.0); ring(p, 1.0, 6, 4.69, 0.0, 0.0);
    } else if (!strcmp(name, "D6d")) {
        ring(p, 1.0, 6, 2.2, 0.9, 0.0); ring(p, 1.0, 6, 2.2, -0.9, PI / 6.0);
    } else if (!strcmp(name, "Td")) {
        const double h = 1.19;
        put(p, 6.0, 0.0, 0.0, 0.0);
        put(p, 1.0, h, h, h); put(p, 1.0, h, -h, -h); put(p, 1.0, -h, h, -h); put(p, 1.0, -h, -h, h);
    } else if (!strcmp(name, "Th")) {
        const double a = 0.5, b = 1.7;
        for (int sx = -1; sx <= 1; sx += 2) for (int sy = -1; sy <= 1; sy += 2) for (int sz = -1; sz <= 1; sz += 2) {
            put(p, 1.0, (double)sx, (double)sy, (double)sz);
        }
        for (int s1 = -1; s1 <= 1; s1 += 2) for (int s2 = -1; s2 <= 1; s2 += 2) {
            put(p, 1.0, 0.0, s1 * a, s2 * b);
            put(p, 1.0, s2 * b, 0.0, s1 * a);
            put(p, 1.0, s1 * a, s2 * b, 0.0);
        }
    } else if (!strcmp(name, "Oh")) {
        put(p, 16.0, 0.0, 0.0, 0.0);
        put(p, 9.0, 3.0, 0.0, 0.0); put(p, 9.0, -3.0, 0.0, 0.0);
        put(p, 9.0, 0.0, 3.0, 0.0); put(p, 9.0, 0.0, -3.0, 0.0);
        put(p, 9.0, 0.0, 0.0, 3.0); put(p, 9.0, 0.0, 0.0, -3.0);
    } else if (!strcmp(name, "Ih")) {
        const double phi = 0.5 * (1.0 + sqrt(5.0));
        for (int s1 = -1; s1 <= 1; s1 += 2) for (int s2 = -1; s2 <= 1; s2 += 2) {
            put(p, 1.0, 0.0, (double)s1, s2 * phi);
            put(p, 1.0, s2 * phi, 0.0, (double)s1);
            put(p, 1.0, (double)s1, s2 * phi, 0.0);
        }
    } else if (!strcmp(name, "Dinfh")) {
        put(p, 7.0, 0.0, 0.0, 1.04); put(p, 7.0, 0.0, 0.0, -1.04);
    } else if (!strcmp(name, "Cinfv")) {
        put(p, 6.0, 0.0, 0.0, 0.0); put(p, 8.0, 0.0, 0.0, 2.13);
    } else {
        return 0;
    }
    return 1;
}

typedef struct zoo_entry { const char *name; int32_t fold; } zoo_entry;
/* the fold of the wedge of the whole group, the site at the centre of mass: the order of the subgroup that keeps one axis
 * as a line (the rotations about it and the mirror planes through it, and the operations that reverse it) -- all of the
 * group for the molecular point groups except the cubic and icosahedral ones, where it is the largest such subgroup */
static const zoo_entry k_zoo[] = {
    {"Ci", 2}, {"Cs", 2}, {"C2", 2}, {"C2v", 4}, {"C2h", 4}, {"C3v", 6}, {"C4v", 8}, {"C3h", 6}, {"S4", 4}, {"S6", 6},
    {"D2", 4}, {"D3", 6}, {"D2d", 8}, {"D2h", 8}, {"D3h", 12}, {"D3d", 12}, {"D4h", 16}, {"D4d", 16}, {"D5d", 20},
    {"D6h", 24}, {"D6d", 24}, {"Td", 8}, {"Th", 8}, {"Oh", 16}, {"Ih", 20}, {"Dinfh", 32}, {"Cinfv", 16}};

/* every direction has exactly one image in the open wedge (directions on its edges are skipped) */
static int check_tiling(const aim_flow_sector *sec, int32_t *tested_out)
{
    int32_t wrong = 0, tested = 0;
    srand(12345);
    for (int s = 0; s < 40000; ++s) {
        double u[3] = {2.0 * rand() / (double)RAND_MAX - 1.0, 2.0 * rand() / (double)RAND_MAX - 1.0,
                       2.0 * rand() / (double)RAND_MAX - 1.0};
        const double nn = sqrt(u[0] * u[0] + u[1] * u[1] + u[2] * u[2]);
        if (nn < 0.2 || nn > 1.0) continue;
        u[0] /= nn; u[1] /= nn; u[2] /= nn;
        int cnt = 0, edge = 0;
        for (int32_t k = 0; k < sec->n_ops; ++k) {
            const double *R = &sec->ops[9 * k];
            const double v[3] = {R[0] * u[0] + R[1] * u[1] + R[2] * u[2], R[3] * u[0] + R[4] * u[1] + R[5] * u[2],
                                 R[6] * u[0] + R[7] * u[1] + R[8] * u[2]};
            const double zl = v[0] * sec->frame[6] + v[1] * sec->frame[7] + v[2] * sec->frame[8];
            double ph = atan2(v[0] * sec->frame[3] + v[1] * sec->frame[4] + v[2] * sec->frame[5],
                              v[0] * sec->frame[0] + v[1] * sec->frame[1] + v[2] * sec->frame[2]);
            if (ph < 0.0) ph += 2.0 * PI;
            if (fabs(zl - sec->z_lo) < 1e-4 || fabs(zl - sec->z_hi) < 1e-4 || fabs(ph - sec->phi_lo) < 1e-4 ||
                fabs(ph - sec->phi_hi) < 1e-4 || fabs(ph - 2.0 * PI) < 1e-4) edge = 1;
            if (zl > sec->z_lo && zl < sec->z_hi && ph > sec->phi_lo && ph < sec->phi_hi) ++cnt;
        }
        if (edge) continue;
        ++tested;
        if (cnt != 1) ++wrong;
    }
    *tested_out = tested;
    return wrong;
}

/* aim_basin's scalar chart integrates full theta and only folds phi. Check the exact subgroup selected by the wedge helper
 * on that second chart: every generic full-sphere direction has one image in phi=[0,2*pi/fold]. */
static int check_phi_only_tiling(const aim_flow_sector *sec, int32_t fold, int32_t *tested_out)
{
    enum { N = 4096 };
    const double golden = 2.399963229728653;
    const double twopi = 2.0 * PI;
    const double width = twopi / (double)fold;
    int32_t tested = 0;
    for (int32_t i = 0; i < N; ++i) {
        const double z = 1.0 - (2.0 * (double)i + 1.0) / (double)N;
        const double r = sqrt(fmax(0.0, 1.0 - z * z));
        const double phi = golden * (double)i + 0.271;
        const double *e1 = &sec->frame[0], *e2 = &sec->frame[3], *e3 = &sec->frame[6];
        const double u[3] = {r * cos(phi) * e1[0] + r * sin(phi) * e2[0] + z * e3[0],
                             r * cos(phi) * e1[1] + r * sin(phi) * e2[1] + z * e3[1],
                             r * cos(phi) * e1[2] + r * sin(phi) * e2[2] + z * e3[2]};
        int32_t count = 0, near_boundary = 0;
        for (int32_t op = 0; op < sec->n_ops; ++op) {
            const double *Q = &sec->ops[9 * op];
            const double v[3] = {Q[0] * u[0] + Q[1] * u[1] + Q[2] * u[2],
                                 Q[3] * u[0] + Q[4] * u[1] + Q[5] * u[2],
                                 Q[6] * u[0] + Q[7] * u[1] + Q[8] * u[2]};
            const double zl = v[0] * e3[0] + v[1] * e3[1] + v[2] * e3[2];
            double ph = atan2(v[0] * e2[0] + v[1] * e2[1] + v[2] * e2[2],
                              v[0] * e1[0] + v[1] * e1[1] + v[2] * e1[2]);
            if (ph < 0.0) ph += twopi;
            if (1.0 - zl * zl < 1e-10) continue;
            if (ph < 1e-6 || fabs(ph - width) < 1e-6 || fabs(ph - twopi) < 1e-6) near_boundary = 1;
            if (ph > 0.0 && ph < width) ++count;
        }
        if (near_boundary) continue;
        ++tested;
        if (count != 1) {
            if (tested_out) *tested_out = tested;
            return count == 0 ? -1 : count;
        }
    }
    if (tested_out) *tested_out = tested;
    return 0;
}

/* the integral over the sphere of x^i y^j z^k */
static double sphere_monomial(int i, int j, int k)
{
    if ((i | j | k) & 1) return 0.0;
    double r = 4.0 * PI;
    const int e[3] = {i, j, k};
    for (int q = 0; q < 3; ++q) for (int m = e[q] - 1; m > 1; m -= 2) r *= (double)m;
    for (int m = i + j + k + 1; m > 1; m -= 2) r /= (double)m;
    return r;
}

/* the wedge's rule, with its nodes summed over the images, integrates every monomial of degree <= L exactly */
static int check_wedge_rule(const aim_flow_sector *sec, const char *name, const char *orient)
{
    for (int variant = 0; variant < 2; ++variant) {
        const int32_t L = 12;
        int32_t n = 0;
        double *d3 = NULL, *w = NULL;
        CHECK(aim_flow_sector_rule(sec, L, variant, &n, &d3, &w) == AIM_OK && n > 0, "%s: wedge rule", name);
        double wsum = 0.0;
        for (int32_t q = 0; q < n; ++q) wsum += w[q];
        CHECK(fabs(wsum * (double)sec->fold - 4.0 * PI) < 1e-10, "%s (%s): the weights of the rule sum to %.10f, 4 pi / fold is %.10f", name,
              orient, wsum, 4.0 * PI / (double)sec->fold);
        double worst = 0.0;
        for (int i = 0; i <= L; ++i) {
            for (int j = 0; i + j <= L; ++j) {
                for (int k = 0; i + j + k <= L; ++k) {
                    double sum = 0.0;
                    for (int32_t q = 0; q < n; ++q) {
                        for (int32_t h = 0; h < sec->n_ops; ++h) {
                            const double *Q = &sec->ops[9 * h], *u = &d3[3 * q];
                            const double v0 = Q[0] * u[0] + Q[1] * u[1] + Q[2] * u[2];
                            const double v1 = Q[3] * u[0] + Q[4] * u[1] + Q[5] * u[2];
                            const double v2 = Q[6] * u[0] + Q[7] * u[1] + Q[8] * u[2];
                            sum += w[q] * pow(v0, i) * pow(v1, j) * pow(v2, k);
                        }
                    }
                    worst = fmax(worst, fabs(sum - sphere_monomial(i, j, k)));
                }
            }
        }
        free(d3);
        free(w);
        CHECK(worst < 1e-9, "%s (%s), rule %d: a monomial of degree %d is integrated with error %.2e", name, orient, variant, (int)L, worst);
    }
    return 0;
}

static int geometry_zoo(void)
{
    double R[9];
    rotation(R);
    const int n = (int)(sizeof(k_zoo) / sizeof(k_zoo[0]));
    for (int i = 0; i < n; ++i) {
        int32_t fold[2] = {0, 0};
        for (int rot = 0; rot < 2; ++rot) {
            pset p;
            CHECK(build_group(&p, k_zoo[i].name), "unknown group %s", k_zoo[i].name);
            if (rot) rotate_points(p.n, p.xyz, R);
            aim_sym_group g;
            CHECK(aim_sym_detect_atoms(p.Z, NULL, NULL, NULL, p.n, p.xyz, 1e-7, 1e-8, &g) == AIM_OK, "%s: group detection",
                  k_zoo[i].name);
            int32_t stab[AIM_SYM_MAX_OPS];
            int32_t ns = 0;
            for (int32_t k = 0; k < g.n_ops && ns < AIM_SYM_MAX_OPS; ++k) stab[ns++] = k;
            /* the directions towards the nearest nuclei, nearest first: the singular directions of the flow */
            double sing[3 * 8];
            int32_t n_sing = 0;
            {
                double d2[MAXP];
                int32_t idx[MAXP];
                int32_t m = 0;
                for (int32_t a = 0; a < p.n; ++a) {
                    const double dx = p.xyz[3 * a] - g.com[0], dy = p.xyz[3 * a + 1] - g.com[1], dz = p.xyz[3 * a + 2] - g.com[2];
                    const double dd = dx * dx + dy * dy + dz * dz;
                    if (dd < 1e-12) continue;
                    int32_t pos = m++;
                    while (pos > 0 && d2[pos - 1] > dd) { d2[pos] = d2[pos - 1]; idx[pos] = idx[pos - 1]; --pos; }
                    d2[pos] = dd;
                    idx[pos] = a;
                }
                for (int32_t q = 0; q < m && n_sing < 8; ++q) {
                    const int32_t a = idx[q];
                    const double dn = sqrt(d2[q]);
                    sing[3 * n_sing + 0] = (p.xyz[3 * a] - g.com[0]) / dn;
                    sing[3 * n_sing + 1] = (p.xyz[3 * a + 1] - g.com[1]) / dn;
                    sing[3 * n_sing + 2] = (p.xyz[3 * a + 2] - g.com[2]) / dn;
                    ++n_sing;
                }
            }
            const double prefer[3] = {0.3, 0.5, 0.81};
            aim_flow_sector sec;
            CHECK(aim_flow_sector_build(&g, stab, ns, g.com, n_sing > 0 ? sing : prefer, sing, n_sing, &sec) == AIM_OK,
                  "%s: sector", k_zoo[i].name);
            fold[rot] = sec.fold;
            CHECK(sec.fold == k_zoo[i].fold, "%s (%s): fold %d, expected %d", k_zoo[i].name, rot ? "rotated" : "aligned",
                  (int)sec.fold, (int)k_zoo[i].fold);
            if (strcmp(k_zoo[i].name, "Td") == 0) {
                int32_t phi_fold = 0, phi_tested = 0;
                const int32_t phi_status = aim_flow_sector_phi_only_fold(&sec, &phi_fold);
                CHECK(g.n_ops == 24 && sec.fold == 8 && phi_status == AIM_OK && phi_fold == 8,
                      "Td (%s): the D2d order-8 subgroup has a certified full-theta azimuth fold in G24",
                      rot ? "rotated" : "aligned");
                if (phi_status == AIM_OK && phi_fold == 8) {
                    const int32_t phi_wrong = check_phi_only_tiling(&sec, phi_fold, &phi_tested);
                    CHECK(phi_wrong == 0 && phi_tested > 4000,
                          "Td (%s): %d of %d generic full-theta directions have other than one azimuth image",
                          rot ? "rotated" : "aligned", (int)phi_wrong, (int)phi_tested);
                }
            }
            int32_t tested = 0;
            const int32_t wrong = check_tiling(&sec, &tested);
            CHECK(wrong == 0 && tested > 10000, "%s (%s): %d of %d directions without exactly one image in the wedge",
                  k_zoo[i].name, rot ? "rotated" : "aligned", (int)wrong, (int)tested);
            if (check_wedge_rule(&sec, k_zoo[i].name, rot ? "rotated" : "aligned")) return 1;
            const double area = (sec.phi_hi - sec.phi_lo) * (sec.z_hi - sec.z_lo) * (double)sec.fold;
            CHECK(fabs(area / (4.0 * PI) - 1.0) < 1e-9, "%s: the wedge is %.9f of the sphere", k_zoo[i].name, area / (4.0 * PI));
            /* the operations of the wedge are operations of the group, the identity first, a closed set of the stabilizer */
            CHECK(sec.n_ops == sec.fold && fabs(sec.ops[0] - 1.0) < 1e-12 && fabs(sec.ops[4] - 1.0) < 1e-12 &&
                      fabs(sec.ops[8] - 1.0) < 1e-12,
                  "%s: the identity comes first", k_zoo[i].name);
            for (int32_t k = 0; k < sec.n_ops; ++k) {
                const double *Q = &sec.ops[9 * k];
                int found = 0;
                for (int32_t q = 0; q < g.n_ops && !found; ++q) {
                    double dmax = 0.0;
                    for (int c = 0; c < 9; ++c) dmax = fmax(dmax, fabs(Q[c] - g.ops[q].R[c]));
                    if (dmax < 1e-8 && sec.stab_pos[k] == q) found = 1;
                }
                CHECK(found, "%s: operation %d of the wedge is not stabilizer operation %d", k_zoo[i].name, (int)k,
                      (int)sec.stab_pos[k]);
            }
            /* the projector of the stabilizer: P = (1/|H|) sum R, idempotent, symmetric, with the trace of the average */
            double P2[9], idem = 0.0, asym = 0.0, tr = 0.0, tr_avg = 0.0;
            for (int r = 0; r < 3; ++r) {
                for (int c = 0; c < 3; ++c) {
                    P2[3 * r + c] = 0.0;
                    for (int m = 0; m < 3; ++m) P2[3 * r + c] += sec.proj[3 * r + m] * sec.proj[3 * m + c];
                }
            }
            for (int c = 0; c < 9; ++c) idem = fmax(idem, fabs(P2[c] - sec.proj[c]));
            for (int r = 0; r < 3; ++r) {
                for (int c = 0; c < 3; ++c) asym = fmax(asym, fabs(sec.proj[3 * r + c] - sec.proj[3 * c + r]));
            }
            tr = sec.proj[0] + sec.proj[4] + sec.proj[8];
            for (int32_t k = 0; k < ns; ++k) tr_avg += (g.ops[stab[k]].R[0] + g.ops[stab[k]].R[4] + g.ops[stab[k]].R[8]) / (double)ns;
            CHECK(idem < 1e-10 && asym < 1e-10 && fabs(tr - tr_avg) < 1e-9, "%s: projector idempotent %.1e symmetric %.1e trace %.6f vs %.6f",
                  k_zoo[i].name, idem, asym, tr, tr_avg);
            /* the projection of a vector and the mapping of its error */
            {
                const double v[3] = {0.31, -0.52, 0.77};
                double pv[3], pe[3], e[3] = {1e-3, 2e-3, 3e-3};
                aim_flow_sector_project(&sec, v, pv);
                aim_flow_sector_project_error(&sec, e, pe);
                for (int r = 0; r < 3; ++r) {
                    const double want = sec.proj[3 * r] * v[0] + sec.proj[3 * r + 1] * v[1] + sec.proj[3 * r + 2] * v[2];
                    CHECK(fabs(pv[r] - want) < 1e-12, "%s: projection", k_zoo[i].name);
                    CHECK(pe[r] >= 0.0 && pe[r] <= 6e-3 + 1e-12, "%s: projected error %.3e", k_zoo[i].name, pe[r]);
                }
                double pv2[3];
                aim_flow_sector_project(&sec, pv, pv2);
                CHECK(fabs(pv2[0] - pv[0]) + fabs(pv2[1] - pv[1]) + fabs(pv2[2] - pv[2]) < 1e-10, "%s: projection is idempotent",
                      k_zoo[i].name);
            }
            /* the cuts: every direction towards a neighbour that falls inside the wedge, not on its edge or its pole, has its
             * t and phi among the cuts */
            {
                double t_cut[40], p_cut[40];
                int32_t n_t = 0, n_p = 0;
                aim_flow_sector_cuts(&sec, sing, n_sing, t_cut, &n_t, p_cut, &n_p, 40);
                for (int32_t q = 0; q < n_sing; ++q) {
                    int on_cut = 0, inside = 0;
                    for (int32_t k = 0; k < sec.n_ops; ++k) {
                        const double *Q = &sec.ops[9 * k];
                        const double *u = &sing[3 * q];
                        const double v[3] = {Q[0] * u[0] + Q[1] * u[1] + Q[2] * u[2], Q[3] * u[0] + Q[4] * u[1] + Q[5] * u[2],
                                             Q[6] * u[0] + Q[7] * u[1] + Q[8] * u[2]};
                        const double zl = v[0] * sec.frame[6] + v[1] * sec.frame[7] + v[2] * sec.frame[8];
                        double ph = atan2(v[0] * sec.frame[3] + v[1] * sec.frame[4] + v[2] * sec.frame[5],
                                          v[0] * sec.frame[0] + v[1] * sec.frame[1] + v[2] * sec.frame[2]);
                        if (ph < -1e-7) ph += 2.0 * PI;
                        if (zl < sec.z_lo - 1e-7 || zl > sec.z_hi + 1e-7) continue;
                        if (1.0 - zl * zl < 1e-10) { inside = 1; on_cut = 1; continue; } /* a pole has no azimuth */
                        if (ph > sec.phi_hi + 1e-7) continue;
                        const double t = pow(0.5 * (1.0 + zl), 0.25);
                        inside = 1;
                        int in_t = (fabs(t - sec.t_lo) < 1e-5 || fabs(t - sec.t_hi) < 1e-5);
                        int in_p = (fabs(ph - sec.phi_lo) < 1e-5 || fabs(ph - sec.phi_hi) < 1e-5);
                        for (int32_t j = 0; j < n_t; ++j) if (fabs(t_cut[j] - t) < 1e-5) in_t = 1;
                        for (int32_t j = 0; j < n_p; ++j) if (fabs(p_cut[j] - ph) < 1e-5) in_p = 1;
                        if (in_t && in_p) on_cut = 1;
                    }
                    CHECK(inside && on_cut, "%s (%s): the direction of neighbour %d has no image on the cut lines of the wedge",
                          k_zoo[i].name, rot ? "rotated" : "aligned", (int)q);
                }
            }
            aim_sym_group_free(&g);
        }
        CHECK(fold[0] == fold[1], "%s: fold %d aligned, %d rotated", k_zoo[i].name, (int)fold[0], (int)fold[1]);
    }
    printf("ok: 27 point groups aligned and rotated: fold, tiling, projector, cut lines, quadrature rule\n");
    fflush(stdout);
    return 0;
}

/* --- 2. the proof on streams ---------------------------------------------------------------------------------------- */

static int proof_on_streams(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "context");
    const double Z[3] = {8.0, 1.0, 1.0};
    const double ideal[9] = {0.0, 0.0, 0.22, 0.0, 1.43, -0.89, 0.0, -1.43, -0.89};
    double bent[9];
    memcpy(bent, ideal, sizeof(bent));
    bent[4] += 0.2; /* one hydrogen moved 0.2 bohr in the molecular plane */
    aim_sym_group g;
    CHECK(aim_sym_detect_atoms(Z, NULL, NULL, NULL, 3, ideal, 1e-7, 1e-8, &g) == AIM_OK && g.n_ops == 4, "water group");
    int32_t stab[4], ns = 0;
    for (int32_t k = 0; k < g.n_ops; ++k) stab[ns++] = k;
    const double center[3] = {0.0, 0.0, 0.22};
    const double hn = sqrt(1.43 * 1.43 + 1.11 * 1.11);
    const double sing[6] = {0.0, 1.43 / hn, -1.11 / hn, 0.0, -1.43 / hn, -1.11 / hn};
    aim_flow_sector sec;
    CHECK(aim_flow_sector_build(&g, stab, ns, center, sing, sing, 2, &sec) == AIM_OK && sec.fold == 4, "water wedge, fold %d",
          (int)sec.fold);
    const double radial_tol = 1e-5 / (16.0 * PI);
    for (int pass = 0; pass < 2; ++pass) {
        double e = 0.0;
        aim_wfn *w = aim_wfn_from_geometry(ctx, 3, Z, pass ? bent : ideal, 0, 1, &e);
        CHECK(w != NULL, "native RHF of %s water", pass ? "bent" : "ideal");
        uint8_t bad[AIM_SYM_MAX_OPS];
        memset(bad, 0, sizeof(bad));
        double worst = 0.0;
        const int ok = aim_flow_sector_spot_check(ctx, w, NULL, center, center, 0.2, 1e-12, 2e-6, radial_tol, 256, 1e-3, &sec,
                                                   bad, &worst);
        if (!pass) {
            CHECK(ok == 1 && worst < 1e-3, "the symmetric water: check %d, worst %.2e", ok, worst);
            for (int32_t k = 0; k < ns; ++k) CHECK(!bad[k], "the symmetric water: operation %d flagged", (int)k);
        } else {
            /* the C2 rotation and the mirror plane that exchange the hydrogens disagree; the molecular plane holds */
            int flagged_c2 = 0, flagged_sy = 0, flagged_sx = 0;
            for (int32_t k = 0; k < sec.n_ops; ++k) {
                const double *Q = &sec.ops[9 * k];
                const int f = bad[sec.stab_pos[k]];
                if (Q[0] < 0.0 && Q[4] < 0.0) flagged_c2 += f;
                else if (Q[0] > 0.0 && Q[4] < 0.0) flagged_sy += f;
                else if (Q[0] < 0.0 && Q[4] > 0.0) flagged_sx += f;
            }
            CHECK(ok == 0 && worst > 1e-2 && flagged_c2 == 1 && flagged_sy == 1 && flagged_sx == 0,
                  "the bent water: check %d, worst %.2e, C2 %d, sigma(y) %d, sigma(x) %d", ok, worst, flagged_c2, flagged_sy,
                  flagged_sx);
            /* the ladder: the operations that disagree are dropped, the rest closed, the wedge rebuilt */
            uint8_t keep[AIM_SYM_MAX_OPS];
            memset(keep, 0, sizeof(keep));
            for (int32_t k = 0; k < ns; ++k) keep[stab[k]] = bad[k] ? 0 : 1;
            keep[0] = 1;
            CHECK(aim_sym_keep_closure(&g, keep, NULL) == AIM_OK, "closure");
            int32_t stab2[4], ns2 = 0;
            for (int32_t k = 0; k < ns; ++k) if (keep[stab[k]]) stab2[ns2++] = stab[k];
            aim_flow_sector sec2;
            CHECK(ns2 == 2 && aim_flow_sector_build(&g, stab2, ns2, center, sing, sing, 2, &sec2) == AIM_OK && sec2.fold == 2,
                  "the subgroup {E, sigma(x)}: %d operations, fold %d", (int)ns2, (int)sec2.fold);
            uint8_t bad2[AIM_SYM_MAX_OPS];
            memset(bad2, 0, sizeof(bad2));
            double worst2 = 0.0;
            CHECK(aim_flow_sector_spot_check(ctx, w, NULL, center, center, 0.2, 1e-12, 2e-6, radial_tol, 256, 1e-3, &sec2, bad2,
                                              &worst2) == 1,
                  "the subgroup holds on the bent water (worst %.2e)", worst2);
            /* the projector of the subgroup keeps the in-plane components only */
            CHECK(fabs(sec2.proj[0]) < 1e-12 && fabs(sec2.proj[4] - 1.0) < 1e-12 && fabs(sec2.proj[8] - 1.0) < 1e-12,
                  "the projector of {E, sigma(x)}: (%.1f %.1f %.1f)", sec2.proj[0], sec2.proj[4], sec2.proj[8]);
        }
        aim_wfn_destroy(w);
    }
    aim_sym_group_free(&g);
    aim_ctx_destroy(ctx);
    printf("ok: streams along the images agree for the symmetric water; the operations that exchange the moved hydrogen are flagged\n");
    fflush(stdout);
    return 0;
}

/* --- 3. the flow ---------------------------------------------------------------------------------------------------- */

typedef struct molecule {
    const char *name;
    int32_t n;
    double Z[16];
    double xyz[48];         /* bohr, aligned with the axes */
    double tol;             /* population tolerance of the flow */
    const char *point_group;
    int32_t group_ops;
    int32_t expected_unique;
    int32_t c1_parity;
    int32_t fold[16];       /* the order of the stabilizer of each atom's basin that the wedge covers, 0 for a basin that is not computed */
    int32_t forbid[16];     /* bit i: the dipole component i of this atom's basin vanishes by the stabilizer (aligned frame) */
    int32_t symmetric_state; /* 1: the native RHF is the full-group stationary state, asked for by name */
} molecule;

/* The native RHF of a test molecule, which is the state whose group the test certifies. In the compact built-in basis (a code-test
 * basis, CONVENTIONS.md, Section 5, Molecular Auto Mode) the cylindrical RHF state of N2 is a saddle of the orbital energy with a
 * symmetry-broken minimum 14.6 mEh below it, and the lowest state, which aim_wfn_from_geometry returns, has S4 and not D_infinity_h.
 * The test is about the wedge of the group of the density, and its tolerances and its density-fitted cartoon were made on the
 * symmetric state (two basins, those of the nuclei; the cc-pVDZ state, the minimum there, gives a cartoon of four), so that N2 asks
 * for the symmetric stationary state by name, as the fixtures of the corpus do (aim_corpus_build_wfn). */
static aim_wfn *native_rhf(aim_ctx *ctx, const molecule *m, const double *xyz, double *e)
{
    return m->symmetric_state
        ? aim_wfn_from_geometry_target_field(ctx, m->n, m->Z, xyz, 0, 1, AIM_SCF_TARGET_FULL_GROUP, NULL, e)
        : aim_wfn_from_geometry(ctx, m->n, m->Z, xyz, 0, 1, e);
}

static void set_atom(molecule *m, double z, double x, double y, double zz)
{
    m->Z[m->n] = z;
    m->xyz[3 * m->n] = x * ANG;
    m->xyz[3 * m->n + 1] = y * ANG;
    m->xyz[3 * m->n + 2] = zz * ANG;
    ++m->n;
}

static int build_molecule(molecule *m, const char *name)
{
    memset(m, 0, sizeof(*m));
    m->name = name;
    if (!strcmp(name, "water")) {
        const double r = 0.9572, th = 104.52 * PI / 180.0;
        set_atom(m, 8.0, 0.0, 0.0, 0.0);
        set_atom(m, 1.0, 0.0, r * sin(0.5 * th), -r * cos(0.5 * th));
        set_atom(m, 1.0, 0.0, -r * sin(0.5 * th), -r * cos(0.5 * th));
        m->tol = 1e-3;
        m->point_group = "C2v"; m->group_ops = 4; m->expected_unique = 2; m->c1_parity = 1;
        m->fold[0] = 4; m->fold[1] = 2; m->fold[2] = 0;
        m->forbid[0] = 0x3; /* O: only z survives */
    } else if (!strcmp(name, "n2")) {
        set_atom(m, 7.0, 0.0, 0.0, -0.5485);
        set_atom(m, 7.0, 0.0, 0.0, 0.5485);
        m->symmetric_state = 1;
        m->tol = 1e-3;
        m->point_group = "Dinfh"; m->group_ops = 32; m->expected_unique = 1; m->c1_parity = 1;
        m->fold[0] = 16; m->fold[1] = 0;
        m->forbid[0] = 0x3;
    } else if (!strcmp(name, "methane")) {
        const double a = 1.0870 / sqrt(3.0);
        set_atom(m, 6.0, 0.0, 0.0, 0.0);
        set_atom(m, 1.0, a, a, a); set_atom(m, 1.0, a, -a, -a); set_atom(m, 1.0, -a, a, -a); set_atom(m, 1.0, -a, -a, a);
        m->tol = 5e-3;
        m->point_group = "Td"; m->group_ops = 24; m->expected_unique = 2; m->c1_parity = 1;
        m->fold[0] = 8; m->fold[1] = 6;
        m->forbid[0] = 0x7; /* C: every component */
    } else if (!strcmp(name, "ethane")) {
        const double cc = 1.5351 / 2.0, ch = 1.0940, hcc = 111.17 * PI / 180.0;
        const double rho = ch * sin(hcc), dz = ch * cos(hcc);
        set_atom(m, 6.0, 0.0, 0.0, cc);
        set_atom(m, 6.0, 0.0, 0.0, -cc);
        for (int k = 0; k < 3; ++k) {
            const double ph = 2.0 * PI * (double)k / 3.0;
            set_atom(m, 1.0, rho * cos(ph), rho * sin(ph), cc + dz);
            set_atom(m, 1.0, rho * cos(ph + PI / 3.0), rho * sin(ph + PI / 3.0), -cc - dz);
        }
        m->tol = 5e-3;
        m->point_group = "D3d"; m->group_ops = 12; m->expected_unique = 2; m->c1_parity = 0;
        m->fold[0] = 6; m->fold[2] = 2;
        m->forbid[0] = 0x3;
    } else if (!strcmp(name, "benzene")) {
        const double rc = 1.397, rh = 1.397 + 1.084;
        for (int k = 0; k < 6; ++k) set_atom(m, 6.0, rc * cos(2.0 * PI * k / 6.0), rc * sin(2.0 * PI * k / 6.0), 0.0);
        for (int k = 0; k < 6; ++k) set_atom(m, 1.0, rh * cos(2.0 * PI * k / 6.0), rh * sin(2.0 * PI * k / 6.0), 0.0);
        m->tol = 3e-3;
        m->point_group = "D6h"; m->group_ops = 24; m->expected_unique = 2; m->c1_parity = 0;
        m->fold[0] = 4; m->fold[6] = 4;
        m->forbid[0] = 0x6; /* the radial direction only: the tangent and the normal of the plane are forbidden */
        m->forbid[6] = 0x6;
    } else {
        return 0;
    }
    return 1;
}

static double wall_s(void)
{
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return (double)t.tv_sec + 1e-9 * (double)t.tv_nsec;
}

typedef struct flow_run {
    aim_basin_flow_result res[16];
    aim_density_basins_report rep;
    int32_t n_unique;
    int32_t group_ops;
    char point_group[16];
    int64_t streams;
    double wall;
} flow_run;

/* Integrate the final represented AO density independently of the SCF orbital contraction. */
static double native_overlap_norm(const aim_wfn *wfn)
{
    if (!wfn || !wfn->dm1_ao || wfn->nao <= 0) return NAN;
    const size_t n = (size_t)wfn->nao;
    if (n > SIZE_MAX / n / sizeof(double)) return NAN;
    double *overlap = (double *)calloc(n * n, sizeof(double));
    if (!overlap) return NAN;
    double norm = NAN;
    if (aim_md_int1e(wfn, overlap, NULL, NULL) == AIM_OK) {
        norm = 0.0;
        for (size_t i = 0; i < n; ++i) {
            for (size_t j = 0; j < n; ++j) {
                norm += wfn->dm1_ao[i * n + j] * overlap[j * n + i];
            }
        }
    }
    free(overlap);
    return norm;
}

static int run_flow(const molecule *m, const double R[9], int32_t c1, flow_run *out)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "context");
    double xyz[48];
    memcpy(xyz, m->xyz, 3u * (size_t)m->n * sizeof(double));
    if (R) rotate_points(m->n, xyz, R);
    double e = 0.0;
    aim_wfn *w = native_rhf(ctx, m, xyz, &e);
    CHECK(w != NULL, "native RHF of %s", m->name);
    double expected_electrons = 0.0;
    for (int32_t b = 0; b < m->n; ++b) expected_electrons += m->Z[b];
    const double independently_integrated_N = native_overlap_norm(w);
    CHECK(w->norm_known && w->norm_nelec == w->nelec && w->nelec == expected_electrons &&
              fabs(w->norm_n - expected_electrons) <= 1e-8 * fmax(1.0, expected_electrons) &&
              isfinite(independently_integrated_N) &&
              fabs(w->norm_n - independently_integrated_N) <= 1e-12 * fmax(1.0, expected_electrons),
          "%s: native orbital overlap norm %.12g, independent AO trace %.12g for %.12g electrons",
          m->name, w->norm_n, independently_integrated_N, expected_electrons);
    aim_basin_flow_options fo;
    memset(&fo, 0, sizeof(fo));
    fo.density_cutoff = 1e-12;
    fo.population_tolerance = m->tol;
    /* Larger automatic-symmetry cases allow the bounded closure refinement to
     * increase its initial angular grid. Small C1 comparisons retain their budget. */
    fo.max_angular_patches = m->c1_parity ? 512 : 0;
    memset(out, 0, sizeof(*out));
    if (!c1) {
        aim_sym_state *st = NULL;
        CHECK(aim_sym_state_build_wfn(ctx, w, &st) == AIM_OK && st, "%s: build the auto symmetry certificate", m->name);
        aim_sym_state_install(ctx, st);
        CHECK(st->kind == AIM_SYM_KIND_WFN && st->certificate_kind == AIM_SYM_CERT_ORBITAL &&
                  st->n_used == m->group_ops && st->used.n_ops == m->group_ops &&
                  strcmp(st->used.schoenflies, m->point_group) == 0,
              "%s: auto certified %s/%d operations; expected %s/%d before basin integration",
              m->name, st->used.schoenflies, (int)st->n_used, m->point_group, (int)m->group_ops);
    }
    out->n_unique = -1;
    const double t0 = wall_s();
    const int32_t rc = aim_integrate_density_basins_flow_sym(ctx, w, NULL, &fo, c1 ? AIM_SYM_C1 : AIM_SYM_MAXIMAL, 16, out->res,
                                                             &out->rep, &out->n_unique);
    out->wall = wall_s() - t0;
    double summed_N = 0.0;
    double closure_allowance = m->tol + 1e4 * fo.density_cutoff + 1e-9 * fmax(1.0, w->norm_n);
    for (int32_t b = 0; b < m->n; ++b) {
        const aim_basin_flow_result *basin = &out->res[b];
        summed_N += basin->N;
        closure_allowance += basin->estimated_error[0];
        if ((!m->c1_parity || rc != AIM_OK) && basin->n_streams > 0) {
            printf("  %s %s basin %d: N %.12g eN %.3e (angular %.3e radial %.3e) patches %d streams %lld failed %d status %d\n",
                   m->name, R ? "rotated" : "aligned", (int)b, basin->N, basin->estimated_error[0],
                   basin->estimated_angular_error[0], basin->estimated_radial_error[0],
                   (int)basin->n_angular_patches, (long long)basin->n_streams,
                   (int)basin->n_failed_streams, (int)basin->status);
        }
    }
    if (!m->c1_parity || rc != AIM_OK) {
        printf("  %s %s: integrated norm %.12g overlap norm %.12g residual %+.3e allowance %.3e\n",
               m->name, R ? "rotated" : "aligned", summed_N, w->norm_n, summed_N - w->norm_n, closure_allowance);
    }
    CHECK(rc == AIM_OK && out->rep.n_basins == m->n && out->rep.n_unconverged_basins == 0,
          "%s%s flow: rc %d, %d basins, %d unconverged", m->name, c1 ? " (C1)" : "", (int)rc, (int)out->rep.n_basins,
          (int)out->rep.n_unconverged_basins);
    CHECK(out->rep.n_electrons == expected_electrons &&
              fabs(out->rep.sum_N - summed_N) <= 1e-12 * fmax(1.0, fabs(summed_N)) &&
              out->rep.closure_residual == out->rep.sum_N - out->rep.n_electrons &&
              fabs(summed_N - w->norm_n) <= closure_allowance,
          "%s%s: population closure %.3e for %.8f electrons exceeds the reported allowance %.3e", m->name,
          c1 ? " (C1)" : "", summed_N - w->norm_n, out->rep.n_electrons, closure_allowance);
    if (!c1) {
        const aim_sym_state *st = aim_sym_state_installed(ctx);
        CHECK(st && st->kind == AIM_SYM_KIND_WFN && st->certificate_kind == AIM_SYM_CERT_ORBITAL &&
                  st->n_used == m->group_ops && st->used.n_ops == m->group_ops &&
                  strcmp(st->used.schoenflies, m->point_group) == 0 && out->n_unique == m->expected_unique,
              "%s: auto certified %s/%d operations and computed %d representatives; expected %s/%d and %d",
              m->name, st ? st->used.schoenflies : "(no state)", st ? (int)st->n_used : 0, (int)out->n_unique,
              m->point_group, (int)m->group_ops, (int)m->expected_unique);
        out->group_ops = st->n_used;
        (void)snprintf(out->point_group, sizeof(out->point_group), "%s", st->used.schoenflies);
    }
    for (int32_t b = 0; b < m->n; ++b) out->streams += out->res[b].n_streams;
    aim_wfn_destroy(w);
    aim_ctx_destroy(ctx);
    return 0;
}

static int agree(const char *label, int32_t b, const char *what, double a, double c, double ea, double ec)
{
    const double allowed = 2.0 * (ea + ec) + 1e-9 * fmax(1.0, fmax(fabs(a), fabs(c)));
    if (fabs(a - c) > allowed) {
        fprintf(stderr, "FAIL: %s basin %d %s: %.10g with the wedge, %.10g without, allowed %.3e (errors %.2e %.2e)\n", label, (int)b,
                what, a, c, allowed, ea, ec);
        return 1;
    }
    return 0;
}

static int agree_oriented(const char *label, int32_t b, const char *what, double aligned, double rotated,
                          double e_aligned, double e_rotated)
{
    const double allowed = 2.0 * (e_aligned + e_rotated) + 1e-9 * fmax(1.0, fmax(fabs(aligned), fabs(rotated)));
    if (fabs(aligned - rotated) > allowed) {
        fprintf(stderr, "FAIL: %s basin %d %s: aligned %.10g, rotated %.10g, allowed %.3e (errors %.2e %.2e)\n",
                label, (int)b, what, aligned, rotated, allowed, e_aligned, e_rotated);
        return 1;
    }
    return 0;
}

static int auto_orientation_parity(const molecule *m, const double R[9], const flow_run *aligned, const flow_run *rotated)
{
    CHECK(aligned->n_unique == m->expected_unique && rotated->n_unique == m->expected_unique &&
              aligned->group_ops == m->group_ops && rotated->group_ops == m->group_ops &&
              strcmp(aligned->point_group, m->point_group) == 0 && strcmp(rotated->point_group, m->point_group) == 0,
          "%s: rotation changed the certified %s group or representative count", m->name, m->point_group);
    for (int32_t b = 0; b < m->n; ++b) {
        const aim_basin_flow_result *a = &aligned->res[b], *r = &rotated->res[b];
        CHECK(a->atom_index == r->atom_index && a->converged && r->converged,
              "%s basin %d: atom index or convergence changed on rotation", m->name, (int)b);
        if (agree_oriented(m->name, b, "N", a->N, r->N, a->estimated_error[0], r->estimated_error[0]) ||
            agree_oriented(m->name, b, "G", a->G, r->G, a->estimated_error[4], r->estimated_error[4]) ||
            agree_oriented(m->name, b, "K", a->K, r->K, a->estimated_error[5], r->estimated_error[5]) ||
            agree_oriented(m->name, b, "L", a->L, r->L, a->estimated_error[4] + a->estimated_error[5],
                           r->estimated_error[4] + r->estimated_error[5])) {
            return 1;
        }
        for (int ax = 0; ax < 3; ++ax) {
            double expected = 0.0, error = 0.0;
            for (int k = 0; k < 3; ++k) {
                expected += R[3 * ax + k] * a->dipole[k];
                error += fabs(R[3 * ax + k]) * a->estimated_error[1 + k];
            }
            if (agree_oriented(m->name, b, "dipole", expected, r->dipole[ax], error, r->estimated_error[1 + ax])) return 1;
        }
    }
    return 0;
}

static int flow_parity_and_orientation(void)
{
    static const char *names[] = {"water", "n2", "methane", "ethane", "benzene"};
    double R[9];
    rotation(R);
    for (int im = 0; im < 5; ++im) {
        molecule m;
        CHECK(build_molecule(&m, names[im]), "molecule %s", names[im]);
        flow_run c1 = {0}, ali, rot;
        const int has_c1_reference = m.c1_parity;
        if (has_c1_reference) CHECK(run_flow(&m, NULL, 1, &c1) == 0, "C1 run of %s", m.name);
        CHECK(run_flow(&m, NULL, 0, &ali) == 0, "aligned run of %s", m.name);
        CHECK(run_flow(&m, R, 0, &rot) == 0, "rotated run of %s", m.name);
        CHECK(ali.n_unique == rot.n_unique && ali.n_unique == m.expected_unique,
              "%s: %d representatives aligned, %d rotated, expected %d of %d basins", m.name,
              (int)ali.n_unique, (int)rot.n_unique, (int)m.expected_unique, (int)m.n);
        if (has_c1_reference) {
            CHECK(c1.n_unique == m.n, "%s: the C1 run integrates every basin (%d of %d)", m.name, (int)c1.n_unique, (int)m.n);
        } else {
            if (auto_orientation_parity(&m, R, &ali, &rot)) return 1;
            for (int32_t b = 0; b < m.n; ++b) {
                if (m.fold[b] > 0 && m.forbid[b]) {
                    for (int ax = 0; ax < 3; ++ax) {
                        if (m.forbid[b] & (1 << ax)) {
                            CHECK(fabs(ali.res[b].dipole[ax]) < 1e-9,
                                  "%s basin %d: forbidden aligned dipole component %d is %.3e", m.name, (int)b, ax,
                                  ali.res[b].dipole[ax]);
                        }
                    }
                }
            }
            printf("  %-8s auto: certified %s (%d ops), %d representatives; aligned/rotated observables and closure agree\n",
                   m.name, ali.point_group, (int)ali.group_ops, (int)ali.n_unique);
        }
        for (int orient = 0; has_c1_reference && orient < 2; ++orient) {
            const flow_run *run = orient ? &rot : &ali;
            const char *label = orient ? "rotated" : "aligned";
            char lab[64];
            snprintf(lab, sizeof(lab), "%s (%s)", m.name, label);
            for (int32_t b = 0; b < m.n; ++b) {
                const aim_basin_flow_result *s = &run->res[b], *c = &c1.res[b];
                CHECK(s->atom_index == c->atom_index, "%s basin %d: atom %d vs %d", lab, (int)b, (int)s->atom_index, (int)c->atom_index);
                CHECK(s->converged && c->converged, "%s basin %d: converged %d / %d", lab, (int)b, (int)s->converged, (int)c->converged);
                if (agree(lab, b, "N", s->N, c->N, s->estimated_error[0], c->estimated_error[0]) ||
                    agree(lab, b, "G", s->G, c->G, s->estimated_error[4], c->estimated_error[4]) ||
                    agree(lab, b, "K", s->K, c->K, s->estimated_error[5], c->estimated_error[5]) ||
                    agree(lab, b, "L", s->L, c->L, s->estimated_error[4] + s->estimated_error[5],
                          c->estimated_error[4] + c->estimated_error[5])) {
                    return 1;
                }
                /* the dipole in the frame of the run: the C1 dipole of the aligned molecule, rotated */
                double dc[3] = {c->dipole[0], c->dipole[1], c->dipole[2]}, ec[3] = {c->estimated_error[1], c->estimated_error[2], c->estimated_error[3]};
                if (orient) {
                    const double d0[3] = {dc[0], dc[1], dc[2]}, e0[3] = {ec[0], ec[1], ec[2]};
                    for (int r = 0; r < 3; ++r) {
                        dc[r] = R[3 * r] * d0[0] + R[3 * r + 1] * d0[1] + R[3 * r + 2] * d0[2];
                        ec[r] = fabs(R[3 * r]) * e0[0] + fabs(R[3 * r + 1]) * e0[1] + fabs(R[3 * r + 2]) * e0[2];
                    }
                }
                for (int ax = 0; ax < 3; ++ax) {
                    if (agree(lab, b, "dipole", s->dipole[ax], dc[ax], s->estimated_error[1 + ax], ec[ax])) return 1;
                }
                /* the dipole the stabilizer forbids is zero: in the aligned frame; rotated, the dipole of an atom on an axis
                 * lies along the rotated axis */
                if (!orient && m.fold[b] > 0 && m.forbid[b]) {
                    for (int ax = 0; ax < 3; ++ax) {
                        if (m.forbid[b] & (1 << ax)) {
                            CHECK(fabs(s->dipole[ax]) < 1e-9, "%s basin %d: forbidden dipole component %d is %.3e", lab, (int)b, ax,
                                  s->dipole[ax]);
                        }
                    }
                }
            }
            /* The bounded parity fixtures retain their explicit C1 stream-count checks. */
            int64_t sym_total = 0, c1_total = 0;
            for (int32_t b = 0; b < m.n; ++b) {
                sym_total += run->res[b].n_streams;
                c1_total += c1.res[b].n_streams;
                if (m.fold[b] >= 4 && run->res[b].n_streams > 0) {
                    const double ratio = (double)run->res[b].n_streams / (double)c1.res[b].n_streams;
                    CHECK(ratio < 0.9, "%s basin %d (fold %d): %lld streams against %lld on the whole sphere", lab, (int)b,
                          (int)m.fold[b], (long long)run->res[b].n_streams, (long long)c1.res[b].n_streams);
                }
            }
            CHECK(sym_total < 0.8 * (double)c1_total, "%s: %lld streams against %lld without symmetry", lab, (long long)sym_total,
                  (long long)c1_total);
            printf("  %-8s %-8s tol %.0e: %lld streams / %lld (C1), %.1f s / %.1f s\n", m.name, label, m.tol, (long long)sym_total,
                   (long long)c1_total, run->wall, c1.wall);
        }
        /* Rotation preserves the representatives. The small parity cases also retain the original stream-count test.
         * Global closure refinement can select different bounded tiers for the larger, symmetry-only cases. */
        for (int32_t b = 0; b < m.n; ++b) {
            const int64_t a = ali.res[b].n_streams, r = rot.res[b].n_streams;
            CHECK((a == 0) == (r == 0), "%s basin %d: %lld streams aligned, %lld rotated", m.name, (int)b, (long long)a, (long long)r);
            if (has_c1_reference && a > 0) {
                CHECK(fabs((double)r / (double)a - 1.0) < 0.25, "%s basin %d: %lld streams aligned, %lld rotated", m.name, (int)b,
                      (long long)a, (long long)r);
            }
        }
        if (!has_c1_reference) {
            printf("  %-8s auto streams aligned/rotated %lld/%lld, %.1f/%.1f s\n", m.name,
                   (long long)ali.streams, (long long)rot.streams, ali.wall, rot.wall);
        }
        fflush(stdout);
    }
    printf("ok: water, N2 and methane have full C1 parity; ethane and benzene retain auto-certified symmetry and orientation checks\n");
    return 0;
}

/* a state that claims more symmetry than the density has: the flow's own proof drops the operations that disagree */
static int lying_state(void)
{
#ifdef AIM_HAVE_HDF5
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "context");
    const double Z[3] = {8.0, 1.0, 1.0};
    const double ideal[9] = {0.0, 0.0, 0.22, 0.0, 1.43, -0.89, 0.0, -1.43, -0.89};
    double bent[9];
    memcpy(bent, ideal, sizeof(bent));
    bent[4] += 0.045;
    double e = 0.0;
    aim_wfn *w = aim_wfn_from_geometry(ctx, 3, Z, bent, 0, 1, &e);
    CHECK(w != NULL, "native RHF of the bent water");
    aim_basin_flow_options fo;
    memset(&fo, 0, sizeof(fo));
    fo.density_cutoff = 1e-12;
    fo.population_tolerance = 5e-4;
    fo.max_angular_patches = 512;
    aim_basin_flow_result ref[3], res[3];
    aim_density_basins_report rr, rs;
    int32_t n_ref = -1, n_sym = -1;
    CHECK(aim_integrate_density_basins_flow_sym(ctx, w, NULL, &fo, AIM_SYM_C1, 3, ref, &rr, &n_ref) == AIM_OK && n_ref == 3,
          "C1 reference of the bent water");
    /* the state that the default tolerances give is Cs; it is replaced by the symmetric frame's group, as a state certified
     * too loosely would be, and the sites are matched within 0.06 bohr, which takes the moved hydrogen (0.045 bohr off) for the
     * image of the other: the oxygen sits on every axis of the frame, so its stabilizer is the whole group, and what protects
     * it is the proof on streams; the second hydrogen is the user's responsibility with so loose a site tolerance and is
     * not compared */
    CHECK(aim_ctx_set_param_f64(ctx, "sym.site_tol", 0.06) == AIM_OK, "site tolerance");
    aim_sym_state *st = NULL;
    CHECK(aim_sym_state_build_wfn(ctx, w, &st) == AIM_OK && st && st->n_used == 2, "the certified group of the bent water is Cs");
    aim_sym_group frame;
    CHECK(aim_sym_detect_atoms(Z, NULL, NULL, NULL, 3, ideal, 1e-7, 1e-8, &frame) == AIM_OK && frame.n_ops == 4, "frame group");
    aim_sym_group_free(&st->used);
    CHECK(aim_sym_group_copy(&frame, &st->used) == AIM_OK, "install the frame group");
    st->used.geom_tol = st->tols.geom_tol;
    st->used.site_tol = st->tols.site_tol;
    st->n_used = frame.n_ops;
    aim_sym_group_free(&frame);
    aim_sym_state_install(ctx, st);
    const int32_t claimed_rc = aim_integrate_density_basins_flow_sym(ctx, w, NULL, &fo, AIM_SYM_MAXIMAL, 3, res, &rs, &n_sym);
    double claimed_allowance = fo.population_tolerance + 1e4 * fo.density_cutoff + 1e-9 * fmax(1.0, w->norm_n);
    for (int32_t b = 0; b < 3; ++b) claimed_allowance += res[b].estimated_error[0];
    printf("claimed bent-water group: status %d, computed %d representatives, residual %+.3e, allowance %.3e, unconverged %d\n",
           (int)claimed_rc, (int)n_sym, rs.sum_N - w->norm_n, claimed_allowance, (int)rs.n_unconverged_basins);
    CHECK(n_sym == 2 && claimed_rc == AIM_ERR_CONVERGE && fabs(rs.sum_N - w->norm_n) > claimed_allowance &&
              rs.n_unconverged_basins == 3,
          "the deliberately false group must refuse global closure: rc=%d representatives=%d", (int)claimed_rc, (int)n_sym);
    int32_t noted = 0;
    for (int32_t i = 0; ctx->sym_state && i < ctx->sym_state->n_site_notes; ++i) {
        const aim_sym_site_note *nt = &ctx->sym_state->site_notes[i];
        if (strcmp(nt->stage, "flow wedge") == 0 && nt->n_before == 4 && nt->n_after == 2 && nt->worst_dev > 1e-2) ++noted;
    }
    CHECK(noted >= 1, "the state does not record that the flow used 2 of 4 operations (%d notes)", (int)noted);
    CHECK(ctx->sym_state && strstr(ctx->sym_state->summary, "disagree") != NULL, "the summary does not say that streams disagree: %s",
          ctx->sym_state ? ctx->sym_state->summary : "(no state)");
    for (int32_t b = 0; b < 2; ++b) {
        CHECK(!agree("bent water with the claimed C2v", b, "N", res[b].N, ref[b].N, res[b].estimated_error[0], ref[b].estimated_error[0]) &&
                  !agree("bent water with the claimed C2v", b, "G", res[b].G, ref[b].G, res[b].estimated_error[4], ref[b].estimated_error[4]),
              "the flow after the fallback is not the C1 flow");
        for (int ax = 0; ax < 3; ++ax) {
            CHECK(!agree("bent water with the claimed C2v", b, "dipole", res[b].dipole[ax], ref[b].dipole[ax],
                         res[b].estimated_error[1 + ax], ref[b].estimated_error[1 + ax]),
                  "the dipole after the fallback is not the C1 dipole");
        }
    }
    aim_wfn_destroy(w);
    aim_ctx_destroy(ctx);
    printf("ok: a state that claims C2v for a Cs density: the flow drops the two operations that disagree and refuses the globally inconsistent population\n");
#else
    printf("skip: no HDF5, no symmetry state to replace\n");
#endif
    return 0;
}

/* --- 4. the Becke partition ---------------------------------------------------------------------------------------- */

/* The partition integrates a density-fitted cartoon from the start (a cartoon has no orbitals, and the fallback of the flow
 * is the same integral). N2 is the case where the wedge is the largest and the cells the simplest: both sites are one orbit
 * with the stabilizer C-infinity-v (fold 16), and the plane that separates the basins is the mirror plane that exchanges
 * them. The cartoon has no kinetic energy density to speak of, so N and the dipole are compared. */
static int cartoon_flow(const molecule *m, const double R[9], int32_t c1, double tol, flow_run *out)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "context");
    double xyz[48];
    memcpy(xyz, m->xyz, 3u * (size_t)m->n * sizeof(double));
    if (R) rotate_points(m->n, xyz, R);
    double e = 0.0;
    aim_wfn *w = native_rhf(ctx, m, xyz, &e);
    CHECK(w != NULL, "native RHF of %s", m->name);
    aim_gaussian_df_report dfr;
    int32_t st = 0;
    aim_gaussian_df *gdf = aim_gaussian_df_build_wfn(ctx, w, NULL, NULL, &dfr, &st);
    CHECK(gdf != NULL && st == AIM_OK, "the density fit of %s", m->name);
    const aim_wfn *cw = aim_gaussian_df_cartoon_wfn(gdf);
    CHECK(cw != NULL, "the cartoon of %s", m->name);
    aim_basin_flow_options fo;
    memset(&fo, 0, sizeof(fo));
    fo.density_cutoff = 1e-12;
    fo.population_tolerance = tol;
    fo.max_angular_patches = 256;
    memset(out, 0, sizeof(*out));
    out->n_unique = -1;
    const double t0 = wall_s();
    const int32_t rc = aim_integrate_density_basins_flow_sym(ctx, cw, NULL, &fo, c1 ? AIM_SYM_C1 : AIM_SYM_MAXIMAL, 16, out->res,
                                                             &out->rep, &out->n_unique);
    out->wall = wall_s() - t0;
    CHECK((rc == AIM_OK || rc == AIM_ERR_CONVERGE) && out->rep.n_basins == m->n, "%s cartoon%s: rc %d, %d basins", m->name,
          c1 ? " (C1)" : "", (int)rc, (int)out->rep.n_basins);
    for (int32_t b = 0; b < m->n; ++b) out->streams += out->res[b].n_streams;
    aim_gaussian_df_destroy(gdf);
    aim_wfn_destroy(w);
    aim_ctx_destroy(ctx);
    return 0;
}

static int becke_against_c1(void)
{
    molecule m;
    CHECK(build_molecule(&m, "n2"), "N2");
    const double tol = 1e-3;
    double R[9];
    rotation(R);
    flow_run c1, ali, rot;
    CHECK(cartoon_flow(&m, NULL, 1, tol, &c1) == 0, "C1 cartoon");
    CHECK(cartoon_flow(&m, NULL, 0, tol, &ali) == 0, "aligned cartoon");
    CHECK(cartoon_flow(&m, R, 0, tol, &rot) == 0, "rotated cartoon");
    CHECK(c1.n_unique == 2 && ali.n_unique == 1 && rot.n_unique == 1, "N2 cartoon: %d basins computed without symmetry, %d aligned, %d rotated",
          (int)c1.n_unique, (int)ali.n_unique, (int)rot.n_unique);
    for (int orient = 0; orient < 2; ++orient) {
        const flow_run *run = orient ? &rot : &ali;
        const char *label = orient ? "N2 cartoon, Becke (rotated)" : "N2 cartoon, Becke (aligned)";
        for (int32_t b = 0; b < m.n; ++b) {
            const aim_basin_flow_result *s = &run->res[b], *c = &c1.res[b];
            if (agree(label, b, "N", s->N, c->N, s->estimated_error[0], c->estimated_error[0])) return 1;
            double dc[3] = {c->dipole[0], c->dipole[1], c->dipole[2]}, ec[3] = {c->estimated_error[1], c->estimated_error[2], c->estimated_error[3]};
            if (orient) {
                const double d0[3] = {dc[0], dc[1], dc[2]}, e0[3] = {ec[0], ec[1], ec[2]};
                for (int r = 0; r < 3; ++r) {
                    dc[r] = R[3 * r] * d0[0] + R[3 * r + 1] * d0[1] + R[3 * r + 2] * d0[2];
                    ec[r] = fabs(R[3 * r]) * e0[0] + fabs(R[3 * r + 1]) * e0[1] + fabs(R[3 * r + 2]) * e0[2];
                }
            }
            for (int ax = 0; ax < 3; ++ax) {
                if (agree(label, b, "dipole", s->dipole[ax], dc[ax], s->estimated_error[1 + ax], ec[ax])) return 1;
            }
        }
        /* the second atom is the image of the first: the same population, the opposite dipole */
        CHECK(run->res[1].N == run->res[0].N, "%s: the populations of the two atoms, %.12f and %.12f", label, run->res[0].N, run->res[1].N);
        if (!orient) {
            for (int ax = 0; ax < 2; ++ax) CHECK(fabs(run->res[0].dipole[ax]) < 1e-9, "%s: the forbidden dipole component %d is %.3e", label, ax, run->res[0].dipole[ax]);
        }
        printf("  %-30s %lld points / %lld (C1), %.1f s / %.1f s\n", label, (long long)run->streams, (long long)c1.streams, run->wall, c1.wall);
        fflush(stdout);
    }
    printf("ok: the Becke partition of the cartoon of N2 on the wedge of its sites' stabilizer, aligned and rotated, against --symmetry off\n");
    return 0;
}

/* A basin as thin as the middle one of toy_nna (three Gaussians near a pitchfork: the middle maximum sits within a few thousandths
 * of a bohr of its saddles, which makes a micro-shell of its beta sphere) is a cell where a product rule on a wedge can miss it, while
 * the Lebedev rule of the whole sphere samples it. With the wedge on the Becke partition the middle basin held 0.0282 for the
 * 0.025977 of the exact trace of toy_nna_0.002 at the tolerance of c_density_basins_pitchfork_0.002, and 0.026004 with an estimate
 * of 1.65e-3 on the sphere; for toy_nna_0.0003 it held 0.004826 (estimate 1.9e-4) for the 0.010062 of the trace on the wedge, and
 * 0.009215 (estimate 5.8e-4) on the sphere. The partition takes the symmetry only for a smooth cartoon with every nucleus on an
 * attractor and no micro-shell: here it integrates the whole sphere of every basin whatever the symmetry mode asks, and the thin
 * basin is within its estimate of the exact trace. */
static int thin_basin(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "context");
    int32_t fmt = 0, perm = 0, st = 0;
    double ortho = 0.0;
    aim_wfn *w = aim_wfn_load_file(AIM_SOURCE_DIR "/tests/data/toy_nna_0.002.wfx", &fmt, &ortho, &perm, &st);
    CHECK(w != NULL && st == AIM_OK, "load toy_nna_0.002.wfx (%d)", (int)st);
    static const double exact_middle = 0.025977;
    flow_run sym, c1;
    for (int pass = 0; pass < 2; ++pass) {
        flow_run *run = pass ? &c1 : &sym;
        aim_basin_flow_options fo;
        memset(&fo, 0, sizeof(fo));
        fo.density_cutoff = 1e-12;
        fo.population_tolerance = 5e-3;
        fo.max_angular_patches = 4096;
        memset(run, 0, sizeof(*run));
        run->n_unique = -1;
        const int32_t rc = aim_integrate_density_basins_flow_sym(ctx, w, NULL, &fo, pass ? AIM_SYM_C1 : AIM_SYM_MAXIMAL, 16, run->res,
                                                                 &run->rep, &run->n_unique);
        CHECK(rc == AIM_OK && run->rep.n_basins == 3 && run->rep.n_unconverged_basins == 0, "toy_nna%s: rc %d, %d basins, %d unconverged",
              pass ? " (C1)" : "", (int)rc, (int)run->rep.n_basins, (int)run->rep.n_unconverged_basins);
    }
    CHECK(sym.n_unique == 3 && c1.n_unique == 3, "toy_nna: %d basins integrated with the symmetry on and %d without, the three are separate cells",
          (int)sym.n_unique, (int)c1.n_unique);
    for (int32_t b = 0; b < 3; ++b) {
        if (agree("toy_nna, Becke", b, "N", sym.res[b].N, c1.res[b].N, sym.res[b].estimated_error[0], c1.res[b].estimated_error[0])) return 1;
    }
    CHECK(fabs(sym.res[2].N - exact_middle) <= sym.res[2].estimated_error[0],
          "toy_nna: the middle basin holds %.7f, the exact trace %.6f, the estimate %.2e", sym.res[2].N, exact_middle,
          sym.res[2].estimated_error[0]);
    printf("ok: the thin basin of toy_nna takes the whole sphere with the symmetry on: middle basin %.6f (exact %.6f), estimate %.1e\n",
           sym.res[2].N, exact_middle, sym.res[2].estimated_error[0]);
    aim_wfn_destroy(w);
    aim_ctx_destroy(ctx);
    return 0;
}

/* The polar maps: r^2 + z^2 = 1, dz/dt against a difference, the ends, the inverse at the ends of a half range, and the
 * power law at each pole; and the power that a ratio of curvatures asks for. */
static int test_chart_polar(void)
{
    static const int32_t powers[5][2] = {{4, 1}, {4, 4}, {10, 6}, {6, 1}, {32, 32}};
    for (int m = 0; m < 5; ++m) {
        const int32_t a = powers[m][0], b = powers[m][1];
        double z, r, d, zp, zm, rr, dd;
        aim_flow_chart_polar(a, b, 0.0, &z, &r, &d);
        CHECK(z == -1.0 && r == 0.0 && d == 0.0, "chart (%d,%d) at t = 0", (int)a, (int)b);
        aim_flow_chart_polar(a, b, 1.0, &z, &r, &d);
        CHECK(z == 1.0 && r == 0.0, "chart (%d,%d) at t = 1", (int)a, (int)b);
        for (int i = 1; i < 50; ++i) {
            const double t = i / 50.0, h = 1e-6;
            aim_flow_chart_polar(a, b, t, &z, &r, &d);
            aim_flow_chart_polar(a, b, t + h, &zp, &rr, &dd);
            aim_flow_chart_polar(a, b, t - h, &zm, &rr, &dd);
            CHECK(fabs(z * z + r * r - 1.0) < 1e-13 && fabs((zp - zm) / (2.0 * h) - d) < 1e-6 * fmax(1.0, d),
                  "chart (%d,%d) at t = %.2f", (int)a, (int)b, t);
        }
        double r1, r2;
        aim_flow_chart_polar(a, b, 1e-4, &z, &r1, &d);
        aim_flow_chart_polar(a, b, 2e-4, &z, &r2, &d);
        CHECK(fabs(log2(r2 / r1) - 0.5 * a) < 2e-2, "chart (%d,%d): power at z = -1", (int)a, (int)b);
        aim_flow_chart_polar(a, b, 1.0 - 0x1p-14, &z, &r1, &d);
        aim_flow_chart_polar(a, b, 1.0 - 0x1p-13, &z, &r2, &d);
        CHECK(fabs(log2(r2 / r1) - 0.5 * b) < 2e-2, "chart (%d,%d): power at z = +1", (int)a, (int)b);
    }
    CHECK(aim_flow_chart_power(0.8) == 4 && aim_flow_chart_power(0.5) == 4 && aim_flow_chart_power(0.2) == 10 &&
              aim_flow_chart_power(1e-3) == 32 && aim_flow_chart_power(-1.0) == 4, "chart powers");
    const double c[3] = {0.0, 0.0, 0.0}, prefer[3] = {0.0, 0.0, 1.0};
    aim_flow_sector sec;
    aim_flow_sector_full(c, prefer, &sec);
    CHECK(sec.n_lo == 4 && sec.n_hi == 1 && sec.t_lo == 0.0 && sec.t_hi == 1.0, "the basic chart");
    sec.z_hi = 0.0;
    aim_flow_sector_set_chart(&sec, 10, 4);
    double z, r, d;
    aim_flow_chart_polar(10, 4, sec.t_hi, &z, &r, &d);
    CHECK(sec.n_lo == 10 && sec.t_lo == 0.0 && fabs(z) < 1e-13, "the inverse of the chart: z = %.3e", z);
    return 0;
}

int main(void)
{
    if (test_chart_polar()) return 1;
    if (geometry_zoo()) return 1;
    if (proof_on_streams()) return 1;
    if (lying_state()) return 1;
    if (flow_parity_and_orientation()) return 1;
    if (becke_against_c1()) return 1;
    if (thin_basin()) return 1;
    printf("PASS: the wedge of the site stabilizer\n");
    return 0;
}
