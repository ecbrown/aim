/*
 * test_scf_linear_symmetry.c -- the density that the native SCF returns for a linear molecule is cylindrical to rounding.
 *
 * The lowest closed-shell state of C2H2, N2, CO2 and CO in cc-pVDZ is the cylindrical minimum, and a linear molecule that the
 * SCF certifies in its full group, D_infinity_h or C_infinity_v, has a density that every operation of the group leaves
 * invariant. The Newton iterates leave the symmetric manifold on their way (the active group of the Fock builds of C2H2 falls from
 * four operations to the identity at the eleventh iteration) and return to it only as fast as they converge: a state that meets the
 * declared convergence (orbital gradient 1e-7, density rotation 1e-8) is cylindrical to a few 1e-9 (C2H2: 5e-9 of the density
 * under the operations of D2h and the quarter turn about the axis, 3.7e-10 of ellipticity at the centre of the C-C bond, where
 * the two transverse curvatures are equal by the axial symmetry). The SCF returns the state polished
 * (aim_scf_axial_orientation, a hundred-thousandth of the declared convergence, the one Newton step that squares that error), and the test
 * measures what comes back, on the density alone (the public entry points):
 *   - the largest |rho(r) - rho(g r)| / rho(r) over 24 points about the molecule, for the reflections in the two planes
 *     through the axis, the quarter turn about it and, for the molecules that are symmetric about a centre, the reflection in
 *     the plane through the centre across the axis and the half turn about an axis across it, is at most 1e-12;
 *   - the ellipticity of the density at the centre of the bond of N2 and C2H2, Hxx / Hyy - 1, is at most 1e-12 in magnitude;
 *   - the state carries no flag (aim_wfn_scf_flag is empty) and has the energy that it had before the symmetry of its density was
 *     measured (1e-9: the polish moves it by 1e-12).
 * The same test runs on the hosted copy of the library.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CHECK(cond, ...) do { if (!(cond)) { fprintf(stderr, "FAIL: "); fprintf(stderr, __VA_ARGS__); fprintf(stderr, "\n"); return 1; } } while (0)

#define N_POINTS 24
#define DEFECT_LIMIT 1e-12

/* one molecule on the z axis: centre_z is the centre of symmetry of the nuclei along the axis (NAN for a molecule that has none),
 * bond_centre says that the centre is the middle of a bond whose density has two equal transverse curvatures there */
typedef struct linear_case {
    const char *name;
    int32_t     n;
    double      Z[4];
    double      z[4];
    double      centre_z;
    int         bond_centre;
    double      energy; /* the energy of the state at the time of the test, to 1e-9 */
} linear_case;

static int check_case(aim_ctx *ctx, const linear_case *c)
{
    double xyz[12], e = 0.0;
    for (int32_t a = 0; a < c->n; ++a) {
        xyz[3 * a] = 0.0;
        xyz[3 * a + 1] = 0.0;
        xyz[3 * a + 2] = c->z[a];
    }
    aim_wfn *w = aim_wfn_from_geometry_basis(ctx, c->n, c->Z, xyz, 0, 0, "cc-pvdz", &e);
    CHECK(w != NULL, "%s: the SCF returned nothing: %s", c->name, aim_last_error_detail());
    CHECK(aim_wfn_scf_flag(w)[0] == '\0', "%s: the cylindrical minimum is flagged: %s", c->name, aim_wfn_scf_flag(w));
    CHECK(fabs(e - c->energy) < 1e-9, "%s: E %.12f, the energy of the state %.12f", c->name, e, c->energy);

    const double zc = isfinite(c->centre_z) ? c->centre_z : 0.0;
    double pts[3 * N_POINTS], rho0[N_POINTS];
    for (int k = 0; k < N_POINTS; ++k) {
        pts[3 * k + 0] = 0.37 + 0.59 * sin(1.7 * k + 0.3) * (1.0 + 0.5 * k / N_POINTS);
        pts[3 * k + 1] = -0.52 + 0.73 * cos(2.3 * k + 0.1);
        pts[3 * k + 2] = zc + 0.9 * sin(0.9 * k + 0.7) * 3.1;
    }
    CHECK(aim_eval_density_batch(ctx, w, N_POINTS, pts, 0, 0, rho0, NULL, NULL, NULL, NULL, NULL) == AIM_OK,
          "%s: the density at the sample points", c->name);
    static const char *const op_name[5] = {"x -> -x", "y -> -y", "quarter turn about the axis", "z -> 2 zc - z",
                                           "half turn about an axis across the centre"};
    const int n_ops = isfinite(c->centre_z) ? 5 : 3;
    double worst = 0.0;
    for (int op = 0; op < n_ops; ++op) {
        double img[3 * N_POINTS], rho1[N_POINTS];
        for (int k = 0; k < N_POINTS; ++k) {
            const double x = pts[3 * k], y = pts[3 * k + 1], z = pts[3 * k + 2];
            double q[3];
            switch (op) {
            case 0: q[0] = -x; q[1] = y; q[2] = z; break;
            case 1: q[0] = x; q[1] = -y; q[2] = z; break;
            case 2: q[0] = -y; q[1] = x; q[2] = z; break;
            case 3: q[0] = x; q[1] = y; q[2] = 2.0 * zc - z; break;
            default: q[0] = x; q[1] = -y; q[2] = 2.0 * zc - z; break;
            }
            img[3 * k] = q[0];
            img[3 * k + 1] = q[1];
            img[3 * k + 2] = q[2];
        }
        CHECK(aim_eval_density_batch(ctx, w, N_POINTS, img, 0, 0, rho1, NULL, NULL, NULL, NULL, NULL) == AIM_OK,
              "%s: the density at the images", c->name);
        double defect = 0.0;
        for (int k = 0; k < N_POINTS; ++k) {
            CHECK(rho0[k] > 1e-6, "%s: the sample point %d has a density of %.2e", c->name, k, rho0[k]);
            defect = fmax(defect, fabs(rho0[k] - rho1[k]) / rho0[k]);
        }
        printf("%-5s  %-42s max |rho(r) - rho(g r)| / rho(r) = %.2e\n", c->name, op_name[op], defect);
        CHECK(defect <= DEFECT_LIMIT, "%s: the density is not invariant under %s: %.3e (limit %.0e)", c->name, op_name[op], defect, DEFECT_LIMIT);
        worst = fmax(worst, defect);
    }
    double ellipticity = 0.0;
    if (c->bond_centre) {
        const double centre[3] = {0.0, 0.0, zc};
        double rho = 0.0, grad[3], hess[9];
        CHECK(aim_eval_density_batch(ctx, w, 1, centre, 2, 0, &rho, grad, hess, NULL, NULL, NULL) == AIM_OK,
              "%s: the Hessian at the centre of the bond", c->name);
        CHECK(hess[0] < 0.0 && hess[4] < 0.0, "%s: the transverse curvatures at the centre are not both negative (%.3e, %.3e)", c->name, hess[0], hess[4]);
        ellipticity = hess[0] / hess[4] - 1.0;
        printf("%-5s  ellipticity at the centre of the bond: Hxx %.12e  Hyy %.12e  Hxx / Hyy - 1 = %.2e\n", c->name, hess[0], hess[4], ellipticity);
        CHECK(fabs(ellipticity) <= DEFECT_LIMIT, "%s: the ellipticity at the centre of the bond is %.3e (limit %.0e)", c->name, ellipticity, DEFECT_LIMIT);
    }
    printf("%-5s  E %.9f  worst defect %.2e  ellipticity %.2e\n", c->name, e, worst, ellipticity);
    aim_wfn_destroy(w);
    return 0;
}

int main(void)
{
    static const linear_case cases[] = {
        {"C2H2", 4, {6, 6, 1, 1}, {-1.137, 1.137, -3.145, 3.145}, 0.0, 1, -76.825738954542},
        {"N2", 2, {7, 7}, {0.0, 2.074}, 1.037, 1, -108.954153466896},
        {"CO2", 3, {8, 6, 8}, {-2.2, 0.0, 2.2}, 0.0, 0, -187.650278705967},
        {"CO", 2, {6, 8}, {0.0, 2.13}, NAN, 0, -112.749388117909},
    };
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "context");
    int rc = 0;
    for (size_t k = 0; k < sizeof(cases) / sizeof(cases[0]); ++k) rc |= check_case(ctx, &cases[k]);
    aim_ctx_destroy(ctx);
    if (rc) return rc;
    printf("PASS: the density of C2H2, N2, CO2 and CO in cc-pVDZ is cylindrical to %.0e.\n", DEFECT_LIMIT);
    return 0;
}
