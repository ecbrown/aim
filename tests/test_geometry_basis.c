/*
 * test_geometry_basis.c -- named and explicit contracted-basis native HF entry points.
 *
 * A one-primitive normalized H Gaussian has a closed-form one-electron HF
 * energy. The H2
 * test cross-checks named cc-pVDZ expansion against the explicit retained
 * shell archive. Methane exercises a nontrivial chemistry basis; the C20
 * STO-3G case is a deliberately slow, all-electron code-path control only.
 * None of the finite-basis molecular energies are presented as basis-set
 * convergence claims.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

#define CHECK(condition, message) do { \
    if (!(condition)) { fprintf(stderr, "FAIL: %s\n", (message)); return 1; } \
} while (0)

static int same_shells(const aim_wfn_basis_shells *a, const aim_wfn_basis_shells *b)
{
    if (a->n_shells != b->n_shells || a->n_primitives != b->n_primitives) return 0;
    const size_t ns = (size_t)a->n_shells, np = (size_t)a->n_primitives;
    return memcmp(a->center_index, b->center_index, ns * sizeof(*a->center_index)) == 0 &&
           memcmp(a->angular_momentum, b->angular_momentum, ns * sizeof(*a->angular_momentum)) == 0 &&
           memcmp(a->is_cartesian, b->is_cartesian, ns * sizeof(*a->is_cartesian)) == 0 &&
           memcmp(a->group_index, b->group_index, ns * sizeof(*a->group_index)) == 0 &&
           memcmp(a->coefficients_are_normalized, b->coefficients_are_normalized,
                  ns * sizeof(*a->coefficients_are_normalized)) == 0 &&
           memcmp(a->primitive_offsets, b->primitive_offsets,
                  (ns + 1u) * sizeof(*a->primitive_offsets)) == 0 &&
           memcmp(a->exponents, b->exponents, np * sizeof(*a->exponents)) == 0 &&
           memcmp(a->contraction_coefficients, b->contraction_coefficients,
                  np * sizeof(*a->contraction_coefficients)) == 0;
}

static int analytic_hydrogen_gaussian(aim_ctx *ctx)
{
    const double z = 1.0, origin[3] = {0.0, 0.0, 0.0};
    const int32_t center[1] = {0}, angular[1] = {0}, cartesian[1] = {0};
    const int32_t group[1] = {0}, normalized[1] = {1}, offsets[2] = {0, 1};
    const double exponent[1] = {1.0}, coefficient[1] = {1.0};
    const aim_wfn_basis_shells basis = {
        1, 1, center, angular, cartesian, group, normalized, offsets, exponent, coefficient
    };
    double energy = NAN;
    aim_wfn *wfn = aim_wfn_from_geometry_shells(ctx, 1, &z, origin, 0, 2, &basis, &energy);
    CHECK(wfn != NULL, "the explicit normalized 1s shell solves one-electron hydrogen");
    const double exact_gaussian_energy = 1.5 - 2.0 * sqrt(2.0 / acos(-1.0));
    CHECK(fabs(energy - exact_gaussian_energy) < 2e-12,
          "one-electron kinetic and point-nuclear attraction match the normalized Gaussian integrals");
    CHECK(fabs(aim_wfn_nelec(wfn) - 1.0) < 1e-12, "the returned hydrogen state retains one electron");
    aim_wfn_basis_shells retained;
    CHECK(aim_wfn_get_basis_shells(wfn, &retained) == AIM_OK && same_shells(&basis, &retained),
          "the explicit hydrogen basis archive is retained exactly");
    aim_wfn_destroy(wfn);
    return 0;
}

static int named_and_explicit_h2(aim_ctx *ctx)
{
    const double z[2] = {1.0, 1.0};
    const double xyz[6] = {0.0, 0.0, -0.7, 0.0, 0.0, 0.7};
    double named_energy = NAN, explicit_energy = NAN;
    aim_wfn *named = aim_wfn_from_geometry_basis_target(
        ctx, 2, z, xyz, 0, 1, AIM_SCF_TARGET_FULL_GROUP, "cc-pvdz", &named_energy);
    CHECK(named != NULL, "named cc-pVDZ H2 converges in the certified full-group target");
    aim_wfn_basis_shells named_basis;
    CHECK(aim_wfn_get_basis_shells(named, &named_basis) == AIM_OK && named_basis.n_shells > 0 &&
          named_basis.n_primitives > named_basis.n_shells,
          "named cc-pVDZ H2 retains contracted shell and primitive metadata");
    aim_wfn *explicit = aim_wfn_from_geometry_shells_target(
        ctx, 2, z, xyz, 0, 1, AIM_SCF_TARGET_FULL_GROUP, &named_basis, &explicit_energy);
    CHECK(explicit != NULL, "the explicit-shell entry accepts the same certified full-group target");
    aim_wfn_basis_shells explicit_basis;
    CHECK(aim_wfn_get_basis_shells(explicit, &explicit_basis) == AIM_OK &&
          same_shells(&named_basis, &explicit_basis), "named and explicit H2 runs preserve the same basis archive");
    CHECK(fabs(named_energy - explicit_energy) < 2e-11,
          "named and explicit cc-pVDZ H2 use the same analytic RHF Hamiltonian and full-group state");
    aim_wfn_destroy(explicit);
    aim_wfn_destroy(named);
    return 0;
}

static int methane_ccpvdz(aim_ctx *ctx)
{
    const double a = 2.05 / sqrt(3.0);
    const double z[5] = {6.0, 1.0, 1.0, 1.0, 1.0};
    const double xyz[15] = {
        0.0, 0.0, 0.0,
        a, a, a,
        a, -a, -a,
        -a, a, -a,
        -a, -a, a
    };
    double energy = NAN;
    aim_wfn *wfn = aim_wfn_from_geometry_basis_target(
        ctx, 5, z, xyz, 0, 1, AIM_SCF_TARGET_FULL_GROUP, "cc-pvdz", &energy);
    if (!wfn) fprintf(stderr, "Full-group target: %s\n", aim_last_error_detail());
    CHECK(wfn != NULL && isfinite(energy), "real tetrahedral methane runs in the named cc-pVDZ full-group target");
    CHECK(fabs(aim_wfn_nelec(wfn) - 10.0) < 1e-10,
          "the methane basis run returns the neutral ten-electron determinant");
    aim_wfn_basis_shells basis;
    CHECK(aim_wfn_get_basis_shells(wfn, &basis) == AIM_OK && basis.n_shells >= 10,
          "methane retains carbon and hydrogen contracted basis records");
    int found_d = 0;
    for (int32_t i = 0; i < basis.n_shells; ++i) if (basis.angular_momentum[i] == 2) found_d = 1;
    CHECK(found_d, "the carbon cc-pVDZ polarization shell is present");
    aim_wfn_destroy(wfn);
    return 0;
}

static int c20_sto3g(aim_ctx *ctx)
{
    /* Vertices of the regular dodecahedron, edge length 2.70 bohr. This is
     * the smallest full C20 all-electron basis control, not an energy-quality
     * result; larger-basis C20 work belongs to the separately bounded slow lane. */
    double z[20], xyz[60] = {0.0};
    const double phi = 0.5 * (1.0 + sqrt(5.0)), scale = 1.35 * phi;
    for (int i = 0; i < 8; ++i)
        for (int j = 0; j < 3; ++j) xyz[3 * i + j] = (i & (1 << j)) ? scale : -scale;
    for (int j = 0; j < 3; ++j)
        for (int k = 0; k < 4; ++k) {
            double *x = xyz + 3 * (8 + 4 * j + k);
            x[(j + 1) % 3] = (k & 1 ? scale : -scale) / phi;
            x[(j + 2) % 3] = (k & 2 ? scale : -scale) * phi;
        }
    for (int i = 0; i < 20; ++i) z[i] = 6.0;
    double energy = NAN;
    aim_wfn *wfn = aim_wfn_from_geometry_basis_target(
        ctx, 20, z, xyz, 0, 1, AIM_SCF_TARGET_FULL_GROUP, "sto-3g", &energy);
    CHECK(wfn != NULL && isfinite(energy), "all-electron dodecahedral C20 reaches the full-group STO-3G code-control target");
    CHECK(fabs(aim_wfn_nelec(wfn) - 120.0) < 1e-9,
          "C20 returns the neutral 120-electron determinant");
    aim_wfn_basis_shells basis;
    CHECK(aim_wfn_get_basis_shells(wfn, &basis) == AIM_OK && basis.n_shells == 60,
          "C20 retains all 60 carbon STO-3G contracted shell records");
    aim_wfn_destroy(wfn);
    return 0;
}

int main(int argc, char **argv)
{
    const char *which = argc > 1 ? argv[1] : "all";
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "create the native HF test context");
    int rc = 0;
    if (strcmp(which, "all") == 0 || strcmp(which, "hydrogen") == 0) rc |= analytic_hydrogen_gaussian(ctx);
    if (!rc && (strcmp(which, "all") == 0 || strcmp(which, "h2") == 0)) rc |= named_and_explicit_h2(ctx);
    if (!rc && (strcmp(which, "all") == 0 || strcmp(which, "methane") == 0)) rc |= methane_ccpvdz(ctx);
    if (!rc && strcmp(which, "c20-sto3g") == 0) rc |= c20_sto3g(ctx);
    if (!rc && strcmp(which, "all") != 0 && strcmp(which, "hydrogen") != 0 &&
        strcmp(which, "h2") != 0 && strcmp(which, "methane") != 0 && strcmp(which, "c20-sto3g") != 0) {
        fprintf(stderr, "unknown geometry-basis case: %s\n", which);
        rc = 2;
    }
    aim_ctx_destroy(ctx);
    if (!rc) printf("PASS: native geometry HF with named and explicit Gaussian basis data (%s)\n", which);
    return rc;
}
