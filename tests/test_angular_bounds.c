/*
 * test_angular_bounds.c -- what the wavefunction constructors and setters accept: angular momentum and numbers
 *
 * The density code holds primitives of total lx + ly + lz <= 6. Raw primitives of total 7 and 8 are accepted where no
 * occupied orbital uses them (the integral engine goes to 8). Gaussian exponents must lie in [1e-30, 1e30] and every
 * other number must be finite. Everything else is refused; before 1.7.0 much of it led out of bounds. Run it under
 * AddressSanitizer to check the second statement.
 *
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int n_fail = 0;

static void check(int ok, const char *what)
{
    if (!ok) {
        fprintf(stderr, "FAIL: %s\n", what);
        ++n_fail;
    }
}

static const double Z1[1] = {1.0}, X1[3] = {0.0, 0.0, 0.0};
static const double pt[3] = {0.4, -0.3, 0.55};

/* one primitive, one orbital */
static aim_wfn *one(int32_t lx, int32_t ly, int32_t lz, double occ, double c, int32_t *st)
{
    int32_t cen[1] = {0}, lxyz[3] = {lx, ly, lz};
    double e[1] = {0.9};
    *st = 99;
    return aim_wfn_create_raw_prims(1, Z1, X1, 1, cen, NULL, lxyz, e, 1, &occ, &c, NULL, 0, NULL, NULL, st);
}

/* density, electronic potential and, with iqa, the IQA integrand at one point (a handle without electrons has no pair
 * density, so no integrand) */
static int fields(aim_ctx *ctx, const aim_wfn *w, int iqa, double out[3])
{
    double rho[1], phi[1], E[3], phi_e[1], E_e[3], u[1] = {0.0};
    if (aim_eval_density_batch(ctx, w, 1, pt, 0, 0, rho, NULL, NULL, NULL, NULL, NULL) != AIM_OK) return 0;
    if (aim_eval_maxwell_fields_batch(ctx, w, 1, pt, iqa ? 0 : -1, phi, E, phi_e, E_e, iqa ? u : NULL) != AIM_OK) {
        return 0;
    }
    out[0] = rho[0];
    out[1] = phi_e[0];
    out[2] = u[0];
    return isfinite(rho[0]) && isfinite(phi_e[0]) && isfinite(u[0]);
}

static void test_bounds(aim_ctx *ctx)
{
    static const int32_t good[4][3] = {{6, 0, 0}, {0, 0, 6}, {2, 2, 2}, {4, 2, 0}};
    static const int32_t high[7][3] = {{7, 0, 0}, {0, 7, 0}, {0, 0, 7}, {4, 3, 0}, {3, 3, 2}, {6, 1, 0}, {8, 0, 0}};
    static const int32_t beyond[5][3] = {{9, 0, 0}, {3, 3, 3}, {14, 0, 0}, {INT32_MAX, 0, 0},
                                         {INT32_MAX, INT32_MAX, INT32_MAX}};
    double out[3];
    int32_t st;
    for (int k = 0; k < 4; ++k) {
        aim_wfn *w = one(good[k][0], good[k][1], good[k][2], 1.0, 1.0, &st);
        check(w && st == AIM_OK && fields(ctx, w, 1, out) && out[0] > 0.0, "total 6 on an occupied primitive");
        aim_wfn_destroy(w);
    }
    for (int k = 0; k < 7; ++k) {
        aim_wfn *w = one(high[k][0], high[k][1], high[k][2], 1.0, 1.0, &st);
        check(!w && st == AIM_ERR_UNSUPPORTED, "total 7 or 8 on an occupied primitive is refused");
        aim_wfn_destroy(w);
        w = one(high[k][0], high[k][1], high[k][2], 0.0, 1.0, &st);
        check(w && st == AIM_OK && fields(ctx, w, 0, out) && out[0] == 0.0 && out[1] == 0.0, "total 7 or 8 on an empty orbital");
        aim_wfn_destroy(w);
    }
    for (int k = 0; k < 5; ++k) {
        aim_wfn *w = one(beyond[k][0], beyond[k][1], beyond[k][2], 0.0, 1.0, &st);
        check(!w && st == AIM_ERR_UNSUPPORTED, "total above 8 is refused");
        aim_wfn_destroy(w);
    }
    aim_wfn *w = one(-1, 0, 0, 1.0, 1.0, &st);
    check(!w && st == AIM_ERR_ARG, "a negative exponent is refused");
    w = one(0, 7, -1, 0.0, 1.0, &st);
    check(!w && st == AIM_ERR_ARG, "a negative exponent is refused whatever the total");
}

/* an s primitive that holds the density beside primitives of total up to 8 that no occupied orbital uses */
static aim_wfn *mixed(double occ1, int32_t *st)
{
    int32_t cen[4] = {0, 0, 0, 0};
    int32_t lxyz[12] = {0, 0, 0, 8, 0, 0, 3, 3, 2, 0, 7, 0};
    double e[4] = {0.8, 1.3, 0.9, 1.1}, occ[2] = {1.0, occ1};
    double C[8] = {1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0};
    return aim_wfn_create_raw_prims(1, Z1, X1, 4, cen, NULL, lxyz, e, 2, occ, C, NULL, 0, NULL, NULL, st);
}

static void test_mixed(aim_ctx *ctx)
{
    int32_t st = 99, tier = -1, tier2 = -1;
    aim_wfn *w = mixed(0.0, &st);
    int32_t cen[1] = {0}, type[1] = {1};
    double e[1] = {0.8}, occ[1] = {1.0}, c[1] = {1.0}, a[3], b[3];
    aim_wfn *s = aim_wfn_create_raw_prims(1, Z1, X1, 1, cen, type, NULL, e, 1, occ, c, NULL, 0, NULL, NULL, NULL);
    check(w && s && st == AIM_OK, "mixed handle");
    if (!w || !s) return;
    check(fields(ctx, w, 1, a) && fields(ctx, s, 1, b) && fabs(a[0] - b[0]) < 1e-14 && fabs(a[1] - b[1]) < 1e-13 &&
              fabs(a[2] - b[2]) < 1e-13,
          "empty high primitives change no field");
    double S[16];
    check(aim_md_int1e(w, S, NULL, NULL) == AIM_OK && S[5] > 0.0, "integrals of the high primitives");

    /* a cumulant mode on a high function is refused and changes nothing */
    double lam = -1.0, M[16] = {0.0};
    M[5] = 1.0;
    aim_wfn_xc_info(w, &tier, NULL, NULL);
    check(aim_wfn_set_cumulant_modes(w, 1, &lam, M) == AIM_ERR_UNSUPPORTED, "mode on a high function");
    M[5] = 0.0;
    M[1] = 1.0; /* one off-diagonal element */
    check(aim_wfn_set_cumulant_modes(w, 1, &lam, M) == AIM_ERR_UNSUPPORTED, "mode coupling to a high function");
    aim_wfn_xc_info(w, &tier2, NULL, NULL);
    check(tier2 == tier && fields(ctx, w, 1, b) && a[2] == b[2], "a refused mode leaves the handle");

    /* a 2-RDM that lists an orbital on a high function is refused */
    int32_t act[2] = {0, 1};
    double d1[4] = {0.5, 0.0, 0.0, 0.5}, d2[16] = {0.0};
    check(aim_wfn_set_active_2rdm(w, 0, NULL, 2, act, NULL, d1, d2) == AIM_ERR_UNSUPPORTED,
          "2-RDM over an orbital on a high function");
    check(aim_wfn_set_1e_exact_cumulant(w) == AIM_OK && fields(ctx, w, 1, b) && fabs(a[0] - b[0]) < 1e-14,
          "the density survives the refusals");
    aim_wfn_destroy(w);
    aim_wfn_destroy(s);

    w = mixed(0.5, &st);
    check(!w && st == AIM_ERR_UNSUPPORTED, "an occupied orbital on a high primitive is refused");
    aim_wfn_destroy(w);

    /* a 1-RDM that rotates occupation onto the high primitive */
    int32_t cen2[2] = {0, 0}, lxyz[6] = {0, 0, 0, 7, 0, 0};
    double e2[2] = {0.8, 1.3}, occ2[2] = {1.0, 0.0}, C2[4] = {1.0, 0.0, 0.0, 1.0}, rdm[4] = {0.5, 0.2, 0.2, 0.5};
    st = 99;
    w = aim_wfn_create_raw_prims(1, Z1, X1, 2, cen2, NULL, lxyz, e2, 2, occ2, C2, rdm, 0, NULL, NULL, &st);
    check(!w && st == AIM_ERR_UNSUPPORTED, "a 1-RDM onto a high primitive is refused");
    aim_wfn_destroy(w);
}

static void test_other_paths(void)
{
    int32_t sa[1] = {0}, sl[1], np[1] = {1}, type[1];
    double e[1] = {0.8}, c[1] = {1.0}, occ[1] = {1.0}, C[36] = {1.0};
    for (int cart = 0; cart < 2; ++cart) {
        sl[0] = 6;
        aim_wfn *w = aim_wfn_create_gto(1, Z1, X1, 1, sa, sl, np, e, c, cart, 1, 1, occ, C);
        check(w != NULL, "GTO shell l = 6");
        aim_wfn_destroy(w);
        sl[0] = 7;
        w = aim_wfn_create_gto(1, Z1, X1, 1, sa, sl, np, e, c, cart, 1, 1, occ, C);
        check(w == NULL, "GTO shell l = 7");
        aim_wfn_destroy(w);
    }
    sl[0] = 0;
    aim_wfn *w = aim_wfn_create_gto(1, Z1, X1, 1, sa, sl, np, e, c, 0, 1, 1, occ, C);
    int32_t at[1] = {0};
    type[0] = 84;
    check(w && aim_wfn_set_edf_primitives(w, 1, at, type, e, c) == AIM_OK, "EDF type 84");
    type[0] = 85;
    check(w && aim_wfn_set_edf_primitives(w, 1, at, type, e, c) != AIM_OK, "EDF type 85");
    aim_wfn_destroy(w);
    int32_t st = 99, cen[1] = {0};
    w = aim_wfn_create_raw_prims(1, Z1, X1, 1, cen, type, NULL, e, 1, occ, c, NULL, 0, NULL, NULL, &st);
    check(!w && st != AIM_OK, "primitive type 85");
    aim_wfn_destroy(w);
}

/* the .wfx explicit exponent block */
static void test_loader_path(void)
{
    for (int l = 6; l <= 7; ++l) {
        const char *path = "test_angular_bounds.wfx";
        FILE *fp = fopen(path, "w");
        if (!fp) {
            check(0, "cannot write a test file");
            return;
        }
        fprintf(fp,
                "<Number of Nuclei>\n1\n</Number of Nuclei>\n"
                "<Number of Occupied Molecular Orbitals>\n1\n</Number of Occupied Molecular Orbitals>\n"
                "<Number of Primitives>\n1\n</Number of Primitives>\n"
                "<Nuclear Charges>\n1.0\n</Nuclear Charges>\n"
                "<Nuclear Cartesian Coordinates>\n0.0 0.0 0.0\n</Nuclear Cartesian Coordinates>\n"
                "<Primitive Centers>\n1\n</Primitive Centers>\n"
                "<Primitive Types>\n1\n</Primitive Types>\n"
                "<Primitive Exponents>\n0.8\n</Primitive Exponents>\n"
                "<Primitive Exponents Lx Ly Lz>\n%d 0 0\n</Primitive Exponents Lx Ly Lz>\n"
                "<Molecular Orbital Occupation Numbers>\n1.0\n</Molecular Orbital Occupation Numbers>\n"
                "<Molecular Orbital Primitive Coefficients>\n<MO Number>\n1\n</MO Number>\n1.0\n"
                "</Molecular Orbital Primitive Coefficients>\n",
                l);
        fclose(fp);
        int32_t fmt = 0, rep = 0, st = 99;
        double oerr = 0.0;
        aim_wfn *w = aim_wfn_load_file(path, &fmt, &oerr, &rep, &st);
        if (l == 6) check(w && st == AIM_OK, "loaded l = 6");
        else check(!w && st == AIM_ERR_PARSE, "loaded l = 7 is refused");
        aim_wfn_destroy(w);
        remove(path);
    }
}

/* two s primitives on centres 3 bohr apart, one orbital */
static aim_wfn *pair(double a0, double a1, double occ, double c0, double z1, double x1, const double *rdm,
                       int32_t check_unit, int32_t *st)
{
    double Z[2] = {1.0, z1}, X[6] = {0.0, 0.0, 0.0, 0.0, 0.0, x1}, e[2] = {a0, a1}, C[2] = {c0, 0.5};
    int32_t cen[2] = {0, 1}, type[2] = {1, 1};
    *st = 99;
    return aim_wfn_create_raw_prims(2, Z, X, 2, cen, type, NULL, e, 1, &occ, C, rdm, check_unit, NULL, NULL, st);
}

static void refused(double a0, double a1, double occ, double c0, double z1, double x1, const double *rdm,
                    const char *what)
{
    for (int32_t unit = 0; unit < 2; ++unit) {
        int32_t st;
        aim_wfn *w = pair(a0, a1, occ, c0, z1, x1, rdm, unit, &st);
        check(!w && st == AIM_ERR_ARG, what);
        aim_wfn_destroy(w);
    }
}

static void test_numbers(aim_ctx *ctx)
{
    const double bad_alpha[7] = {NAN, -1.0, 0.0, INFINITY, -INFINITY, 1e31, 1e-31};
    for (int k = 0; k < 7; ++k) {
        refused(bad_alpha[k], 0.9, 1.0, 0.5, 1.0, 3.0, NULL, "bad first exponent");
        refused(0.9, bad_alpha[k], 1.0, 0.5, 1.0, 3.0, NULL, "bad second exponent");
        int32_t sa[2] = {0, 1}, sl[2] = {0, 2}, np[2] = {1, 1};
        double Z[2] = {1.0, 1.0}, X[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 3.0}, e[2] = {0.9, 0.9}, c[2] = {1.0, 1.0};
        double occ[1] = {1.0}, C[6] = {1.0};
        e[1] = bad_alpha[k];
        aim_wfn *w = aim_wfn_create_gto(2, Z, X, 2, sa, sl, np, e, c, 0, 1, 1, occ, C);
        check(!w, "bad GTO exponent");
        aim_wfn_destroy(w);
        e[1] = 0.9;
        w = aim_wfn_create_gto(2, Z, X, 2, sa, sl, np, e, c, 0, 1, 1, occ, C);
        check(w != NULL, "GTO handle");
        if (!w) continue;
        int32_t at[1] = {0}, type[1] = {1};
        double ex[1] = {bad_alpha[k]}, co[1] = {1.0}, before[3], after[3];
        check(fields(ctx, w, 1, before), "fields before");
        check(aim_wfn_set_edf_primitives(w, 1, at, type, ex, co) == AIM_ERR_ARG, "bad EDF exponent");
        check(fields(ctx, w, 1, after) && after[0] == before[0], "a refused EDF leaves the handle");
        double lam = bad_alpha[k], M[36] = {1.0};
        if (!isfinite(lam)) {
            check(aim_wfn_set_cumulant_modes(w, 1, &lam, M) == AIM_ERR_ARG, "non-finite mode weight");
            M[7] = lam;
            lam = -1.0;
            check(aim_wfn_set_cumulant_modes(w, 1, &lam, M) == AIM_ERR_ARG, "non-finite mode matrix");
            check(fields(ctx, w, 1, after) && after[2] == before[2], "a refused mode leaves the integrand");
        }
        aim_wfn_destroy(w);
    }
    const double nonfinite[3] = {NAN, INFINITY, -INFINITY};
    for (int k = 0; k < 3; ++k) {
        double v = nonfinite[k];
        refused(0.9, 0.9, v, 0.5, 1.0, 3.0, NULL, "non-finite occupation");
        refused(0.9, 0.9, 1.0, v, 1.0, 3.0, NULL, "non-finite coefficient");
        refused(0.9, 0.9, 0.0, v, 1.0, 3.0, NULL, "non-finite coefficient in an empty orbital");
        refused(0.9, 0.9, 1.0, 0.5, v, 3.0, NULL, "non-finite charge");
        refused(0.9, 0.9, 1.0, 0.5, 1.0, v, NULL, "non-finite coordinate");
        refused(0.9, 0.9, 1.0, 0.5, 1.0, k ? 1e308 : -1.1e6, NULL, "coordinate beyond 1e6 bohr");
        refused(0.9, 0.9, 1.0, 0.5, 1.0, 3.0, &v, "non-finite 1-RDM");
        int32_t sa[1] = {0}, sl[1] = {0}, np[1] = {1};
        double e[1] = {0.9}, c[1] = {v}, occ[1] = {1.0}, C[1] = {1.0};
        check(!aim_wfn_create_gto(1, Z1, X1, 1, sa, sl, np, e, c, 0, 1, 1, occ, C), "non-finite GTO contraction");
        c[0] = 1.0;
        C[0] = v;
        check(!aim_wfn_create_gto(1, Z1, X1, 1, sa, sl, np, e, c, 0, 1, 1, occ, C), "non-finite GTO orbital");
        C[0] = 1.0;
        occ[0] = v;
        check(!aim_wfn_create_gto(1, Z1, X1, 1, sa, sl, np, e, c, 0, 1, 1, occ, C), "non-finite GTO occupation");
    }
    /* a huge finite occupation is written without converting it to an integer */
    {
        int32_t st;
        aim_wfn *w = pair(0.9, 0.9, 1e300, 0.5, 1.0, 3.0, NULL, 0, &st);
        check(w && st == AIM_OK, "huge occupation");
        if (w) check(aim_wfn_write_wfx3(w, "test_angular_bounds.wfx") == AIM_OK, "writing it");
        aim_wfn_destroy(w);
        remove("test_angular_bounds.wfx");
    }
    /* the ends of the accepted range, together and apart: finite integrals and fields */
    const double end[3] = {1e-30, 1.0, 1e30};
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            for (int far = 0; far < 2; ++far) {
                int32_t st;
                aim_wfn *w = pair(end[i], end[j], 1.0, 0.5, 1.0, far ? 1e4 : 3.0, NULL, 0, &st);
                double S[4], T[4], V[4], out[3];
                check(w && st == AIM_OK, "accepted exponent range");
                if (w) {
                    check(aim_md_int1e(w, S, T, V) == AIM_OK && isfinite(S[1]) && isfinite(T[1]) && isfinite(V[1]),
                          "integrals at the ends of the range");
                    check(fields(ctx, w, 1, out), "fields at the ends of the range");
                }
                aim_wfn_destroy(w);
            }
        }
    }
    int32_t st = 99, cen[1] = {0}, type[1] = {1};
    double e[1] = {1.0}, occ[1] = {1.0}, C[1] = {1.0};
    check(!aim_wfn_create_raw_prims(1, Z1, X1, 46341, cen, type, NULL, e, 1, occ, C, NULL, 0, NULL, NULL, &st) &&
              st == AIM_ERR_RANGE,
          "too many primitives");
    /* the GTO constructor: more orbitals or AO functions than its square matrices can index */
    int32_t sa[1] = {0}, sl[1] = {0}, np[1] = {1};
    double c[1] = {1.0};
    check(!aim_wfn_create_gto(1, Z1, X1, 1, sa, sl, np, e, c, 0, 1, 46341, occ, C), "too many GTO orbitals");
    enum { NSH = 65536 };
    int32_t *many = (int32_t *)calloc(3 * NSH, sizeof(int32_t));
    double *num = (double *)malloc(2 * NSH * sizeof(double));
    if (many && num) {
        for (int k = 0; k < NSH; ++k) {
            many[2 * NSH + k] = 1; /* one primitive per s shell on atom 0 */
            num[k] = 1.0;
            num[NSH + k] = 1.0;
        }
        check(!aim_wfn_create_gto(1, Z1, X1, NSH, many, many + NSH, many + 2 * NSH, num, num + NSH, 0, 1, 1, occ, C),
              "too many AO functions");
    } else {
        check(0, "allocation");
    }
    free(many);
    free(num);
}

int main(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    if (!ctx) return 1;
    test_bounds(ctx);
    test_mixed(ctx);
    test_other_paths();
    test_loader_path();
    test_numbers(ctx);
    aim_ctx_destroy(ctx);
    printf(n_fail ? "test_angular_bounds: %d FAILURES\n" : "test_angular_bounds: all gates passed\n", n_fail);
    return n_fail ? 1 : 0;
}
