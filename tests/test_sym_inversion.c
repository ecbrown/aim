/*
 * test_sym_inversion.c -- the inversion is not a mirror, and the point-group symbol follows from the group.
 *
 * Until this test the inversion was classified as a mirror with normal x (an improper involution has the trace +1 for
 * a mirror and -3 for the inversion). The inversion is the first operation after the identity of every
 * centrosymmetric molecule, so it took the x-mirror slot of the basin integrator: the atom at an inversion centre
 * integrated a half space with its dipole multiplied by the fold instead of projected, the BIE samples were reflected
 * about the plane x = centre (points that are no image under any symmetry), and the true x mirror was never examined.
 *
 *   1. geometry zoo: operation count, symbol, mirror count and inversion of 27 point sets, from Ci to Ih; the
 *      symbols that the operation counts alone cannot tell (24 operations with 12 proper rotations: Td, Th, D6h, D6d)
 *      are among them, and the mirror counts of ethane D3d (3), ethylene D2h (3) and benzene D6h (7);
 *   2. a centrosymmetric molecule without a mirror and with an atom at the inversion centre (He at the origin, H at
 *      +-(1.2, 0.5, 0.3), +-(0.7, -1.1, 0.9) and +-(-0.5, 0.3, 1.6) bohr, native RHF; two pairs would leave every atom
 *      in one plane and the group would be C2h): the certified group is Ci with no mirror, and the project run with
 *      the BIE (coarse tolerance) gives the explicit C1 run's populations, dipoles and potentials; the dipole of the
 *      centre basin is zero. With the old classification the group is called Cs, the centre-basin dipole is
 *      (0, -0.058, -0.092) instead of 0, and its V_ne, V_H, V_xc and E_BIE are off by 2.2, 0.7, 0.14 and 1.7 hartree
 *      because the BIE samples are the images of a reflection about x = centre.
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

/* an atom of charge z and every image of it about the z axis: n_fold rotations by 2 pi / n_fold from angle a0 */
static void ring(pset *p, double z, int n_fold, double r, double h, double a0)
{
    for (int k = 0; k < n_fold; ++k) {
        const double a = a0 + 2.0 * 3.14159265358979323846 * (double)k / (double)n_fold;
        put(p, z, r * cos(a), r * sin(a), h);
    }
}

static void build(pset *p, const char *name)
{
    memset(p, 0, sizeof(*p));
    if (!strcmp(name, "Ci")) {
        put(p, 2.0, 0.0, 0.0, 0.0);
        put(p, 1.0, 1.2, 0.5, 0.3);   put(p, 1.0, -1.2, -0.5, -0.3);
        put(p, 1.0, 0.7, -1.1, 0.9);  put(p, 1.0, -0.7, 1.1, -0.9);
        put(p, 1.0, -0.5, 0.3, 1.6);  put(p, 1.0, 0.5, -0.3, -1.6);
    } else if (!strcmp(name, "Cs")) { /* planar HOCl */
        put(p, 8.0, 0.0, 0.0, 0.0); put(p, 1.0, 1.8, 0.2, 0.0); put(p, 17.0, -1.0, 3.2, 0.0);
    } else if (!strcmp(name, "C2")) { /* skew H2O2 */
        put(p, 8.0, 1.38, 0.0, 0.0); put(p, 8.0, -1.38, 0.0, 0.0);
        put(p, 1.0, 1.65, 1.25, 1.2); put(p, 1.0, -1.65, -1.25, 1.2);
    } else if (!strcmp(name, "C2v")) { /* water */
        put(p, 8.0, 0.0, 0.0, 0.22); put(p, 1.0, 1.43, 0.0, -0.89); put(p, 1.0, -1.43, 0.0, -0.89);
    } else if (!strcmp(name, "C2h")) { /* planar trans-difluoroethene */
        put(p, 6.0, 1.26, 0.0, 0.0); put(p, 6.0, -1.26, 0.0, 0.0);
        put(p, 9.0, 2.4, 2.1, 0.0);  put(p, 9.0, -2.4, -2.1, 0.0);
    } else if (!strcmp(name, "C3v")) { /* ammonia */
        put(p, 7.0, 0.0, 0.0, 0.3); ring(p, 1.0, 3, 1.77, -0.4, 0.0);
    } else if (!strcmp(name, "C4v")) { /* square pyramid */
        put(p, 16.0, 0.0, 0.0, 1.5); ring(p, 9.0, 4, 2.9, 0.0, 0.0);
    } else if (!strcmp(name, "C3h")) { /* two eclipsed triangles above and below the plane, and a twisted one in it */
        ring(p, 1.0, 3, 1.9, 0.9, 0.0); ring(p, 1.0, 3, 1.9, -0.9, 0.0); ring(p, 9.0, 3, 2.5, 0.0, 0.35);
    } else if (!strcmp(name, "S4")) { /* two generic S4 orbits (x,y,z) (-y,x,-z) (-x,-y,z) (y,-x,-z); one alone is a D2d disphenoid */
        const double q[2][3] = {{1.7, 0.5, 0.9}, {0.8, 1.9, 0.4}};
        for (int i = 0; i < 2; ++i) {
            put(p, 1.0, q[i][0], q[i][1], q[i][2]);   put(p, 1.0, -q[i][1], q[i][0], -q[i][2]);
            put(p, 1.0, -q[i][0], -q[i][1], q[i][2]); put(p, 1.0, q[i][1], -q[i][0], -q[i][2]);
        }
    } else if (!strcmp(name, "S6")) { /* two generic orbits: a C3 ring and its inversion images (one orbit is a D3d antiprism) */
        ring(p, 1.0, 3, 1.8, 0.9, 0.2);
        ring(p, 1.0, 3, 2.4, 0.3, 1.0);
        for (int k = 0; k < 6; ++k) put(p, 1.0, -p->xyz[3 * k], -p->xyz[3 * k + 1], -p->xyz[3 * k + 2]);
    } else if (!strcmp(name, "D2")) { /* generic point and its three C2 images */
        put(p, 1.0, 1.7, 0.5, 0.9);  put(p, 1.0, -1.7, -0.5, 0.9);
        put(p, 1.0, -1.7, 0.5, -0.9); put(p, 1.0, 1.7, -0.5, -0.9);
    } else if (!strcmp(name, "D3")) { /* generic point, C3 images, and the C2 images about x */
        ring(p, 1.0, 3, 1.8, 0.9, 0.2);
        for (int k = 0; k < 3; ++k) put(p, 1.0, p->xyz[3 * k], -p->xyz[3 * k + 1], -p->xyz[3 * k + 2]);
    } else if (!strcmp(name, "D2d")) { /* allene */
        put(p, 6.0, 0.0, 0.0, 0.0); put(p, 6.0, 0.0, 0.0, 2.5); put(p, 6.0, 0.0, 0.0, -2.5);
        put(p, 1.0, 1.75, 0.0, 3.6);  put(p, 1.0, -1.75, 0.0, 3.6);
        put(p, 1.0, 0.0, 1.75, -3.6); put(p, 1.0, 0.0, -1.75, -3.6);
    } else if (!strcmp(name, "D2h")) { /* ethylene */
        put(p, 6.0, 1.26, 0.0, 0.0); put(p, 6.0, -1.26, 0.0, 0.0);
        put(p, 1.0, 2.33, 1.74, 0.0); put(p, 1.0, 2.33, -1.74, 0.0);
        put(p, 1.0, -2.33, 1.74, 0.0); put(p, 1.0, -2.33, -1.74, 0.0);
    } else if (!strcmp(name, "D3h")) { /* BF3 */
        put(p, 5.0, 0.0, 0.0, 0.0); ring(p, 9.0, 3, 2.6, 0.0, 0.0);
    } else if (!strcmp(name, "D3d")) { /* staggered ethane */
        put(p, 6.0, 0.0, 0.0, 1.45); put(p, 6.0, 0.0, 0.0, -1.45);
        ring(p, 1.0, 3, 1.95, 2.15, 0.0); ring(p, 1.0, 3, 1.95, -2.15, 3.14159265358979323846 / 3.0);
    } else if (!strcmp(name, "D4h")) { /* square planar XeF4 */
        put(p, 54.0, 0.0, 0.0, 0.0); ring(p, 9.0, 4, 3.1, 0.0, 0.0);
    } else if (!strcmp(name, "D4d")) { /* square antiprism */
        ring(p, 1.0, 4, 2.0, 0.9, 0.0); ring(p, 1.0, 4, 2.0, -0.9, 3.14159265358979323846 / 4.0);
    } else if (!strcmp(name, "D5d")) { /* staggered pentagons (ferrocene-like) */
        ring(p, 6.0, 5, 2.3, 1.6, 0.0); ring(p, 6.0, 5, 2.3, -1.6, 3.14159265358979323846 / 5.0);
    } else if (!strcmp(name, "D6h")) { /* benzene */
        ring(p, 6.0, 6, 2.64, 0.0, 0.0); ring(p, 1.0, 6, 4.69, 0.0, 0.0);
    } else if (!strcmp(name, "D6d")) { /* hexagonal antiprism: 24 operations, 12 of them proper rotations */
        ring(p, 1.0, 6, 2.2, 0.9, 0.0); ring(p, 1.0, 6, 2.2, -0.9, 3.14159265358979323846 / 6.0);
    } else if (!strcmp(name, "Td")) { /* methane */
        const double h = 1.19;
        put(p, 6.0, 0.0, 0.0, 0.0);
        put(p, 1.0, h, h, h); put(p, 1.0, h, -h, -h); put(p, 1.0, -h, h, -h); put(p, 1.0, -h, -h, h);
    } else if (!strcmp(name, "Th")) { /* pyritohedron: cube corners and the cyclic (0, +-a, +-b) points */
        const double a = 0.5, b = 1.7;
        for (int sx = -1; sx <= 1; sx += 2) for (int sy = -1; sy <= 1; sy += 2) for (int sz = -1; sz <= 1; sz += 2) {
            put(p, 1.0, (double)sx, (double)sy, (double)sz);
        }
        for (int s1 = -1; s1 <= 1; s1 += 2) for (int s2 = -1; s2 <= 1; s2 += 2) {
            put(p, 1.0, 0.0, s1 * a, s2 * b);
            put(p, 1.0, s2 * b, 0.0, s1 * a);
            put(p, 1.0, s1 * a, s2 * b, 0.0);
        }
    } else if (!strcmp(name, "Oh")) { /* SF6 */
        put(p, 16.0, 0.0, 0.0, 0.0);
        put(p, 9.0, 3.0, 0.0, 0.0); put(p, 9.0, -3.0, 0.0, 0.0);
        put(p, 9.0, 0.0, 3.0, 0.0); put(p, 9.0, 0.0, -3.0, 0.0);
        put(p, 9.0, 0.0, 0.0, 3.0); put(p, 9.0, 0.0, 0.0, -3.0);
    } else if (!strcmp(name, "Ih")) { /* icosahedron: (0, +-1, +-phi) and cyclic permutations */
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
    }
}

typedef struct zoo_entry {
    const char *name;
    int32_t n_ops, n_mirror, inversion;
} zoo_entry;

int main(void)
{
    static const zoo_entry zoo[] = {
        {"Ci", 2, 0, 1}, {"Cs", 2, 1, 0}, {"C2", 2, 0, 0}, {"C2v", 4, 2, 0}, {"C2h", 4, 1, 1},
        {"C3v", 6, 3, 0}, {"C4v", 8, 4, 0}, {"C3h", 6, 1, 0}, {"S4", 4, 0, 0}, {"S6", 6, 0, 1},
        {"D2", 4, 0, 0}, {"D3", 6, 0, 0}, {"D2d", 8, 2, 0}, {"D2h", 8, 3, 1}, {"D3h", 12, 4, 0},
        {"D3d", 12, 3, 1}, {"D4h", 16, 5, 1}, {"D4d", 16, 4, 0}, {"D5d", 20, 5, 1}, {"D6h", 24, 7, 1},
        {"D6d", 24, 6, 0}, {"Td", 24, 6, 0}, {"Th", 24, 3, 1}, {"Oh", 48, 9, 1}, {"Ih", 120, 15, 1}
    };
    const int32_t n_zoo = (int32_t)(sizeof(zoo) / sizeof(zoo[0]));
    for (int32_t i = 0; i < n_zoo; ++i) {
        pset p;
        build(&p, zoo[i].name);
        aim_sym_group g;
        CHECK(aim_sym_detect_atoms(p.Z, NULL, NULL, NULL, p.n, p.xyz, 1e-7, 1e-8, &g) == AIM_OK,
              "%s: detection", zoo[i].name);
        int32_t n_mir = 0;
        for (int32_t k = 0; k < g.n_ops; ++k) {
            const aim_sym_op *op = &g.ops[k];
            const double tr = op->R[0] + op->R[4] + op->R[8];
            CHECK(!(op->is_mirror && fabs(tr + 3.0) < 1e-6), "%s: operation %d is the inversion and a mirror",
                  zoo[i].name, (int)k);
            if (op->is_mirror) {
                ++n_mir;
                CHECK(fabs(tr - 1.0) < 1e-6 && op->det < 0.0, "%s: mirror %d trace %.3f det %.1f", zoo[i].name,
                      (int)k, tr, op->det);
            }
        }
        CHECK(g.n_ops == zoo[i].n_ops && strcmp(g.schoenflies, zoo[i].name) == 0 &&
                  n_mir == zoo[i].n_mirror && g.is_centrosym == zoo[i].inversion,
              "%s: %d operations (expected %d), symbol %s, %d mirrors (expected %d), inversion %d (expected %d)",
              zoo[i].name, (int)g.n_ops, (int)zoo[i].n_ops, g.schoenflies, (int)n_mir, (int)zoo[i].n_mirror,
              (int)g.is_centrosym, (int)zoo[i].inversion);
        aim_sym_group_free(&g);
    }
    {
        static const char *lin[2] = {"Dinfh", "Cinfv"};
        for (int i = 0; i < 2; ++i) {
            pset p;
            build(&p, lin[i]);
            aim_sym_group g;
            CHECK(aim_sym_detect_atoms(p.Z, NULL, NULL, NULL, p.n, p.xyz, 1e-7, 1e-8, &g) == AIM_OK, "%s", lin[i]);
            CHECK(strcmp(g.schoenflies, lin[i]) == 0, "linear symbol %s (expected %s)", g.schoenflies, lin[i]);
            aim_sym_group_free(&g);
        }
    }
    printf("ok: 27 point sets, symbols and mirror counts\n");
    fflush(stdout);

    /* the centrosymmetric molecule without a mirror, atom at the centre */
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "context");
    /* the native RHF converges the orbital gradient to 1e-7: its density is symmetric to a few 1e-8 */
    CHECK(aim_ctx_set_param_f64(ctx, "sym.state_tol", 1e-6) == AIM_OK, "state tolerance");
    pset ci;
    build(&ci, "Ci");
    double e_scf = 0.0;
    aim_wfn *w = aim_wfn_from_geometry(ctx, ci.n, ci.Z, ci.xyz, 0, 1, &e_scf);
    CHECK(w != NULL, "native RHF of the centrosymmetric molecule");
    {
        aim_sym_group g;
        CHECK(aim_sym_detect_wfn(ctx, w, &g) == AIM_OK, "state-certified group");
        CHECK(g.n_ops == 2 && strcmp(g.schoenflies, "Ci") == 0 && g.is_centrosym && !g.ops[1].is_mirror,
              "certified group: %d operations, symbol %s, inversion %d, operation 1 mirror %d", (int)g.n_ops,
              g.schoenflies, (int)g.is_centrosym, (int)g.ops[1].is_mirror);
        aim_sym_group_free(&g);
    }
#ifdef AIM_HAVE_HDF5
    {
        /* the whole project run with the BIE: the potentials at the sample points of the symmetric run, which are
         * the sector samples of the representatives (reflected about x = centre before the fix: points that are no
         * image under the inversion), against the explicit C1 run */
        const char *wfx = AIM_BINARY_DIR "/test_sym_inversion.wfx";
        const char *h5_sym = AIM_BINARY_DIR "/test_sym_inversion_sym.aimh5";
        const char *h5_c1 = AIM_BINARY_DIR "/test_sym_inversion_c1.aimh5";
        CHECK(aim_wfn_write_wfx3(w, wfx) == AIM_OK, "write the WFX");
        CHECK(aim_wfx_to_h5(wfx, h5_sym) == AIM_OK && aim_wfx_to_h5(wfx, h5_c1) == AIM_OK, "WFX to AIM-H5");
        CHECK(aim_ctx_set_param_str(ctx, "obs.aom_mode", "off", NULL, 0) == AIM_OK, "no AOM");
        CHECK(aim_ctx_set_param_str(ctx, "basin.bie_partition", "topological_component_sum", NULL, 0) == AIM_OK,
              "select the component sum for inversion parity");
        aim_h5_project_options po;
        memset(&po, 0, sizeof(po));
        po.compute_bie = AIM_H5_BIE_ON;
        po.population_tolerance = 1e-2;
        po.scale_factor = 0.6;
        int32_t ncp = 0, nat = 0;
        time_t t0 = time(NULL);
        int32_t rc = aim_h5_run_project_ext(ctx, h5_sym, &po, &ncp, &nat);
        printf("  symmetric run %ld s\n", (long)(time(NULL) - t0));
        CHECK(rc == AIM_OK || rc == AIM_ERR_CONVERGE, "project run (maximal symmetry): rc %d", (int)rc);
        po.force_c1_symmetry = 1;
        CHECK(aim_ctx_set_param_str(ctx, "basin.c1_symmetry", "on", NULL, 0) == AIM_OK, "set C1");
        time_t t1 = time(NULL);
        rc = aim_h5_run_project_ext(ctx, h5_c1, &po, &ncp, &nat);
        printf("  C1 run %ld s\n", (long)(time(NULL) - t1));
        CHECK(aim_ctx_set_param_str(ctx, "basin.c1_symmetry", "off", NULL, 0) == AIM_OK, "reset C1");
        CHECK(rc == AIM_OK || rc == AIM_ERR_CONVERGE, "project run (C1): rc %d", (int)rc);
        aim_atom_result as[16], ac[16];
        aim_basin_error es[16], ec[16];
        int32_t ns = 0, nc = 0, hs = 0, hc = 0;
        CHECK(aim_h5_read_basins(h5_sym, &ns, &hs, 16, as, es) == AIM_OK &&
                  aim_h5_read_basins(h5_c1, &nc, &hc, 16, ac, ec) == AIM_OK && ns == ci.n && nc == ci.n && hs && hc,
              "read the basin tables");
        static const char *comp[3] = {"V_ne_electron", "V_ee_hartree", "V_ee_xc"};
        double vs[3][16], vc[3][16], es_h[16], es_x[16];
        int32_t nr = 0, ncol = 0;
        for (int c = 0; c < 3; ++c) {
            CHECK(aim_h5_read_bie_matrix(h5_sym, comp[c], &nr, &ncol, 16, vs[c]) == AIM_OK && nr == ci.n &&
                      aim_h5_read_bie_matrix(h5_c1, comp[c], &nr, &ncol, 16, vc[c]) == AIM_OK && nr == ci.n,
                  "read %s", comp[c]);
        }
        CHECK(aim_h5_read_bie_matrix(h5_sym, "error_estimate_V_ee_hartree", &nr, &ncol, 16, es_h) == AIM_OK &&
                  aim_h5_read_bie_matrix(h5_sym, "error_estimate_V_ee_xc", &nr, &ncol, 16, es_x) == AIM_OK,
              "read the error estimates");
        /* the basins with the trivial stabilizer are computed by the same quadrature in both runs and agree to the last
         * digits; the centre basin is the only one with a wedge (the hemisphere about the neighbour, weight 2), so its
         * quadrature points are not those of the C1 run and the two agree to the accuracy of the coarse tolerance */
        double worst = 0.0, worst_outer = 0.0;
        for (int32_t b = 0; b < ci.n; ++b) {
            printf("  basin %d: E_BIE %.6f / %.6f  V_ne %.6f / %.6f  V_H %.6f / %.6f  V_xc %.6f / %.6f  (n_points %lld / %lld)\n",
                   (int)b, as[b].E_BIE, ac[b].E_BIE, vs[0][b], vc[0][b], vs[1][b], vc[1][b], vs[2][b], vc[2][b],
                   (long long)es[b].n_points, (long long)ec[b].n_points);
            for (int c = 0; c < 3; ++c) {
                const double d = fabs(vs[c][b] - vc[c][b]);
                if (b == 0) worst = fmax(worst, d);
                else worst_outer = fmax(worst_outer, d);
            }
        }
        printf("  worst |V(sym) - V(C1)| = %.3e hartree at the centre, %.3e elsewhere\n", worst, worst_outer);
        CHECK(fabs(as[0].dipole[0]) < 1e-2 && fabs(as[0].dipole[1]) < 1e-2 && fabs(as[0].dipole[2]) < 1e-2,
              "centre basin at the inversion centre: dipole (%.3e %.3e %.3e), the true value is 0", as[0].dipole[0],
              as[0].dipole[1], as[0].dipole[2]);
        CHECK(worst < 2e-2 && worst_outer < 2e-3, "BIE potentials differ from the C1 run by %.3e hartree at the centre, %.3e elsewhere",
              worst, worst_outer);
        for (int32_t b = 0; b < ci.n; ++b) {
            const double scale = b == 0 ? 10.0 : 1.0;
            CHECK(fabs(as[b].N - ac[b].N) < 2e-3 * scale && fabs(as[b].G - ac[b].G) < 1e-2 * scale &&
                      fabs(as[b].E_BIE - ac[b].E_BIE) < 2e-3 * scale,
                  "basin %d: N %.6f vs C1 %.6f, G %.5f vs %.5f, E_BIE %.6f vs %.6f", (int)b, as[b].N, ac[b].N,
                  as[b].G, ac[b].G, as[b].E_BIE, ac[b].E_BIE);
            for (int ax = 0; ax < 3; ++ax) {
                CHECK(fabs(as[b].dipole[ax] - ac[b].dipole[ax]) < 2e-3 * scale, "basin %d dipole %d: %.4e vs C1 %.4e",
                      (int)b, ax, as[b].dipole[ax], ac[b].dipole[ax]);
            }
        }
    }
    printf("ok: project run of the centrosymmetric molecule\n");
#else
    printf("skip: no HDF5, no project run\n");
#endif
    fflush(stdout);
    aim_wfn_destroy(w);
    aim_ctx_destroy(ctx);
    printf("PASS: inversion is no mirror\n");
    return 0;
}
