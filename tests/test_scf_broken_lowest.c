/*
 * test_scf_broken_lowest.c -- the LOWEST geometry route returns the symmetry-broken RHF minimum of the compact built-in basis,
 * certified, flagged and in one orientation, for HF, CO and HCO+ (public API only, in both library forms).
 *
 * In the compact basis (a code-test basis, CONVENTIONS.md Section 5, item 3) the cylindrical RHF state of a linear molecule can
 * be a saddle of the orbital energy, with a symmetry-broken minimum below it:
 *   - HF (R = 1.73 bohr) has a lowest determinant sigma^8 pi^2 that breaks the symmetry of the pi shell; the cylindrical
 *     sigma^6 pi^4 state is 0.79 Ha above it and PySCF's default start already reaches the broken state.
 *   - CO (R = 2.13) has a cylindrical state at -105.753519806 Ha with two degenerate negative modes (-0.353 Ha, Delta symmetry)
 *     of the orbital Hessian, and a broken minimum 19.1 mEh below it. The Newton starts reach the saddle at F = 0 and -0.002 au
 *     and the minimum at +0.002 au, so a route that compared nothing returned two branches in one finite-field series.
 *   - HCO+ (the corpus geometry) is the same case (19.1 mEh, two modes of -0.348 Ha).
 * The route has to return the minimum at every field, say that it breaks the symmetry and that its symmetric configurations
 * are not lower, and name the GASSCF route for the symmetric state. The state is one of a continuous orbit (the rotations
 * about the axis, a null mode of the Hessian) and is returned in one canonical orientation, so that the same molecule
 * translated off the origin has the same density at the translated points.
 *
 * The energies are those of PySCF 2.15.1 on the same integrals (stability.rhf_internal followed to the minimum, two rounds
 * for CO and HCO+; the Hellmann-Feynman checks of the finite-field energies are independent of any reference).
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

#define CHECK(cond, ...) do { if (!(cond)) { fprintf(stderr, "FAIL: "); fprintf(stderr, __VA_ARGS__); fprintf(stderr, "\n"); return 1; } } while (0)

#define HF_RHF_HA      (-94.817723614961)   /* PySCF, the example's reference for HF at 1.73 bohr */
#define CO_CYL_HA      (-105.753519805951)  /* the cylindrical saddle of CO (PySCF's default start) */
#define CO_RHF_HA      (-105.772603696322)  /* the broken minimum that PySCF's stability analysis follows to */
#define HCOP_RHF_HA    (-107.385436196284)  /* HCO+ at the corpus geometry, the broken minimum */
#define HCOP_CYL_HA    (-107.366325890071)
#define ENERGY_TOL     2e-9
#define FIELD_STEP     0.002

/* The state is returned with the words that say its symmetric configurations were compared and are not lower, and that name the
 * route to the symmetric multiconfigurational state. At least one of the two symmetric configurations of the shell (completed,
 * emptied) converged, or nothing was compared; "genuine broken symmetry" is said exactly when both converged, and the flag says
 * "did not converge" for each that did not (the emptied shell of HCO+ does not converge at the time of writing: the test asks for
 * the consistency, not for that failure). */
static int check_flag(const char *what, const aim_wfn *w)
{
    const char *flag = aim_wfn_scf_flag(w);
    int not_converged = 0;
    for (const char *p = flag; (p = strstr(p, "did not converge")) != NULL; p += 16) ++not_converged;
    CHECK(strstr(flag, "symmetry-broken solution") != NULL &&
          strstr(flag, "the symmetric configurations are not lower") != NULL &&
          strstr(flag, "available through GASSCF") != NULL &&
          not_converged < 2 && (strstr(flag, "genuine broken symmetry") != NULL) == (not_converged == 0),
          "%s: the flag of the state does not say that it breaks the symmetry, that a symmetric configuration was compared and where "
          "the symmetric state is: '%s'", what, flag);
    return 0;
}

/* The density of the molecule translated by `shift` at the translated points equals that of the molecule at the origin: the
 * same member of the orbit of broken states, so no orientation about the axis is left to rounding. */
static int same_density_translated(aim_ctx *ctx, const char *what, const aim_wfn *w, const aim_wfn *ws, const double shift[3])
{
    enum { NP = 10 };
    static const double pts[NP][3] = {{0.3, 0.2, 0.1}, {0.0, 0.9, 0.8}, {0.7, 0.0, 1.2}, {-0.5, 0.6, 1.7}, {0.9, -0.4, 0.4},
                                      {0.2, -0.8, -0.3}, {-0.6, -0.2, 0.9}, {0.5, 0.5, 0.5}, {1.1, 0.3, 1.0}, {0.0, 0.4, -0.7}};
    double xyz[3 * NP], xyz_s[3 * NP], rho[NP], rho_s[NP];
    for (int p = 0; p < NP; ++p)
        for (int k = 0; k < 3; ++k) { xyz[3 * p + k] = pts[p][k]; xyz_s[3 * p + k] = pts[p][k] + shift[k]; }
    CHECK(aim_eval_density_batch(ctx, w, NP, xyz, 0, 0, rho, NULL, NULL, NULL, NULL, NULL) == AIM_OK &&
          aim_eval_density_batch(ctx, ws, NP, xyz_s, 0, 0, rho_s, NULL, NULL, NULL, NULL, NULL) == AIM_OK, "%s: density evaluation", what);
    double worst = 0.0;
    for (int p = 0; p < NP; ++p) {
        CHECK(isfinite(rho[p]) && isfinite(rho_s[p]), "%s: the density at point %d is not finite", what, p);
        worst = fmax(worst, fabs(rho[p] - rho_s[p]) / fmax(1e-3, fabs(rho[p])));
    }
    printf("  %s: the density at ten points differs from that of the translated molecule by %.2e (relative)\n", what, worst);
    CHECK(worst < 1e-7, "%s: the translated molecule is in another orientation about the axis (density differs by %.2e)", what, worst);
    return 0;
}

static int hf_case(aim_ctx *ctx)
{
    const double Z[2] = {9.0, 1.0};
    const double xyz[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 1.73};

    double e0 = 0.0;
    aim_wfn *w0 = aim_wfn_from_geometry(ctx, 2, Z, xyz, 0, 0, &e0);
    CHECK(w0 != NULL, "HF: the LOWEST geometry SCF returned nothing: %s", aim_last_error_detail());
    printf("HF  E %.12f (reference %.12f, difference %+.2e)\n  %s\n", e0, HF_RHF_HA, e0 - HF_RHF_HA, aim_wfn_scf_flag(w0));
    CHECK(fabs(e0 - HF_RHF_HA) < ENERGY_TOL, "HF: RHF energy %.12f, reference %.12f Ha", e0, HF_RHF_HA);
    if (check_flag("HF", w0)) return 1;
    CHECK(strcmp(aim_last_error_detail(), aim_wfn_scf_flag(w0)) == 0,
          "HF: aim_last_error_detail() is not the flag right after the call");

    /* the molecule off the origin, as Part II of the example builds it */
    const double shift[3] = {7.0, -5.0, 10.0};
    double xyz_s[6], e_s = 0.0;
    for (int a = 0; a < 2; ++a)
        for (int k = 0; k < 3; ++k) xyz_s[3 * a + k] = xyz[3 * a + k] + shift[k];
    aim_wfn *ws = aim_wfn_from_geometry(ctx, 2, Z, xyz_s, 0, 0, &e_s);
    CHECK(ws != NULL, "HF: the shifted geometry SCF returned nothing: %s", aim_last_error_detail());
    CHECK(fabs(e_s - HF_RHF_HA) < ENERGY_TOL, "HF: shifted RHF energy %.12f, reference %.12f Ha", e_s, HF_RHF_HA);
    if (check_flag("HF shifted", ws)) return 1;
    if (same_density_translated(ctx, "HF", w0, ws, shift)) return 1;
    aim_wfn_destroy(ws);

    /* the finite-field builds of Part I of the example, at the molecule and 10 bohr along the axis */
    double ef[2] = {0.0, 0.0};
    for (int s = 0; s < 2; ++s) {
        const double field[3] = {0.0, 0.0, (s ? +FIELD_STEP : -FIELD_STEP)};
        aim_wfn *wf = aim_wfn_from_geometry_field(ctx, 2, Z, xyz, 0, 0, field, &ef[s]);
        CHECK(wf != NULL, "HF: the build at Fz = %+.3f returned nothing: %s", field[2], aim_last_error_detail());
        CHECK(isfinite(ef[s]), "HF: the energy at Fz = %+.3f is not finite", field[2]);
        if (check_flag("HF in a field", wf)) return 1;
        aim_wfn_destroy(wf);

        double xyz_z[6], e_z = 0.0;
        memcpy(xyz_z, xyz, sizeof(xyz_z));
        xyz_z[2] += 10.0;
        xyz_z[5] += 10.0;
        aim_wfn *wz = aim_wfn_from_geometry_field(ctx, 2, Z, xyz_z, 0, 0, field, &e_z);
        CHECK(wz != NULL && isfinite(e_z), "HF: the build at Fz = %+.3f, 10 bohr along the axis, returned nothing or a non-finite energy: %s",
              field[2], aim_last_error_detail());
        if (check_flag("HF in a field along the axis", wz)) return 1;
        /* a neutral molecule: its energy in a uniform field does not depend on where it is */
        CHECK(fabs(e_z - ef[s]) < 1e-8, "HF: the energy at Fz = %+.3f differs by %.2e when the molecule is 10 bohr along the axis",
              field[2], e_z - ef[s]);
        aim_wfn_destroy(wz);
    }
    double mu[3] = {0.0, 0.0, 0.0};
    CHECK(aim_md_molecular_dipole(w0, NULL, mu) == AIM_OK, "HF: the dipole of the field-free state");
    const double slope = (ef[1] - ef[0]) / (2.0 * FIELD_STEP);
    const double alpha = -(ef[1] + ef[0] - 2.0 * e0) / (FIELD_STEP * FIELD_STEP);
    printf("  Fz = +-%.3f: E %.12f / %.12f; -dE/dF %+.8f against mu_z %+.8f (difference %+.2e); alpha_zz %.5f\n",
           FIELD_STEP, ef[0], ef[1], -slope, mu[2], mu[2] + slope, alpha);
    /* the central difference of the energy differs from its slope at F = 0 by beta F^2 / 6 (beta, the first hyperpolarizability),
     * about 1e-6 here */
    CHECK(fabs(mu[2] + slope) < 1e-5, "HF: the energies at +-%.3f au do not follow the dipole of the field-free state "
          "(dE/dF %+.8f, -mu_z %+.8f)", FIELD_STEP, slope, -mu[2]);
    CHECK(alpha > 0.1 && alpha < 20.0, "HF: the energies at +-%.3f au give the polarizability %.5f", FIELD_STEP, alpha);
    aim_wfn_destroy(w0);
    return 0;
}

/* CO: the broken minimum at every field of the finite-field series, never the cylindrical saddle. */
static int co_case(aim_ctx *ctx)
{
    const double Z[2] = {6.0, 8.0};
    const double xyz[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 2.13};
    double e[3] = {0.0, 0.0, 0.0}, mu_z[3] = {0.0, 0.0, 0.0};
    for (int s = 0; s < 3; ++s) {
        const double field[3] = {0.0, 0.0, (s - 1) * FIELD_STEP};
        aim_wfn *w = aim_wfn_from_geometry_field(ctx, 2, Z, xyz, 0, 0, field, &e[s]);
        CHECK(w != NULL, "CO: the build at Fz = %+.3f returned nothing: %s", field[2], aim_last_error_detail());
        printf("CO  Fz = %+.3f  E %.12f\n", field[2], e[s]);
        if (check_flag("CO", w)) return 1;
        double mu[3] = {0.0, 0.0, 0.0};
        CHECK(aim_md_molecular_dipole(w, NULL, mu) == AIM_OK, "CO: the dipole at Fz = %+.3f", field[2]);
        mu_z[s] = mu[2];
        aim_wfn_destroy(w);
    }
    /* the minimum, not the saddle: 19.1 mEh below it at F = 0 (the saddle is what aim returned at F = 0 and -0.002 before) */
    CHECK(fabs(e[1] - CO_RHF_HA) < ENERGY_TOL, "CO: RHF energy %.12f, the broken minimum of PySCF %.12f Ha", e[1], CO_RHF_HA);
    CHECK(e[1] < CO_CYL_HA - 0.019, "CO: the energy %.12f is not below the cylindrical saddle %.12f by 19 mEh", e[1], CO_CYL_HA);
    /* one branch in the series: the energies follow the dipole of the state (Hellmann-Feynman) */
    const double slope = (e[2] - e[0]) / (2.0 * FIELD_STEP);
    const double alpha_e = -(e[2] + e[0] - 2.0 * e[1]) / (FIELD_STEP * FIELD_STEP);
    const double alpha_mu = (mu_z[2] - mu_z[0]) / (2.0 * FIELD_STEP);
    printf("  -dE/dF %+.8f against mu_z %+.8f (difference %+.2e); alpha_zz %.5f from the energies, %.5f from the dipoles\n",
           -slope, mu_z[1], mu_z[1] + slope, alpha_e, alpha_mu);
    /* the central difference of the energy differs from its slope at F = 0 by beta F^2 / 6 (beta, the first hyperpolarizability),
     * about 1e-6 here; a build on another branch is off by 5 */
    CHECK(fabs(mu_z[1] + slope) < 1e-5, "CO: the energies at 0 and +-%.3f au are not on one branch (dE/dF %+.8f, -mu_z %+.8f)",
          FIELD_STEP, slope, -mu_z[1]);
    /* alpha_zz of the broken branch: PySCF, dipoles at +-0.002 au of the state followed in the field, 4.14121 (the saddle: 4.45482) */
    CHECK(fabs(alpha_mu - 4.14121) < 1e-4, "CO: alpha_zz %.5f from the dipoles at +-%.3f au, PySCF 4.14121 on the broken branch", alpha_mu, FIELD_STEP);
    CHECK(fabs(alpha_e - alpha_mu) < 2e-3, "CO: alpha_zz %.5f from the energies against %.5f from the dipoles", alpha_e, alpha_mu);
    return 0;
}

/* HCO+ of the corpus: the broken minimum with its flag (the corpus test refuses its response, a null mode). */
static int hcop_case(aim_ctx *ctx)
{
    const double Z[3] = {1.0, 6.0, 8.0};
    const double xyz[9] = {0.0, 0.0, -2.06, 0.0, 0.0, 0.0, 0.0, 0.0, 2.09};
    double e = 0.0;
    aim_wfn *w = aim_wfn_from_geometry(ctx, 3, Z, xyz, +1, 0, &e);
    CHECK(w != NULL, "HCO+: the LOWEST geometry SCF returned nothing: %s", aim_last_error_detail());
    printf("HCO+  E %.12f (broken minimum of PySCF %.12f, cylindrical saddle %.12f)\n", e, HCOP_RHF_HA, HCOP_CYL_HA);
    CHECK(fabs(e - HCOP_RHF_HA) < ENERGY_TOL, "HCO+: RHF energy %.12f, the broken minimum of PySCF %.12f Ha", e, HCOP_RHF_HA);
    CHECK(e < HCOP_CYL_HA - 0.019, "HCO+: the energy %.12f is not below the cylindrical saddle %.12f by 19 mEh", e, HCOP_CYL_HA);
    if (check_flag("HCO+", w)) return 1;
    aim_wfn_destroy(w);
    return 0;
}

int main(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    if (!ctx) return 1;
    const int rc = hf_case(ctx) || co_case(ctx) || hcop_case(ctx);
    aim_ctx_destroy(ctx);
    if (rc) return 1;
    printf("PASS: the native LOWEST SCF returns the symmetry-broken minimum of HF, CO and HCO+ in the compact basis, flagged, in one orientation.\n");
    return 0;
}
