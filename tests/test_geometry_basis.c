/*
 * test_geometry_basis.c -- named and explicit contracted-basis native HF entry points.
 *
 * A one-primitive normalized H Gaussian has a closed-form one-electron HF
 * energy. The H2
 * test cross-checks named cc-pVDZ expansion against the explicit retained
 * shell archive. Methane exercises a nontrivial chemistry basis. The C20
 * STO-3G case is the all-electron control of the open-shell refusal of the
 * full-group target: neutral C20 has two electrons in the four-fold g_u
 * shell, so no closed-shell determinant has the group (its state is the
 * GASSCF one of tests/test_open_shell_c20.c). The large-tangent case is a
 * closed-shell full-group target whose symmetry-preserving orbital tangent
 * has more than 512 rotations (the cap of the releases up to 1.1.0).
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

#define CHECK(condition, ...) do { \
    if (!(condition)) { fprintf(stderr, "FAIL: "); fprintf(stderr, __VA_ARGS__); fputc('\n', stderr); return 1; } \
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
    /* Vertices of the regular dodecahedron, edge length 2.70 bohr. Neutral C20 in STO-3G has 120 electrons in 60 doubly occupied
     * orbitals, and the orbitals of its Ih Fock operator come in shells of 1, 3, 4 and 5 degenerate orbitals. The shells end at the
     * 59th and at the 63rd orbital and the 60th is the first of the four-fold g_u shell, the Hueckel HOMO of the dodecahedron (a_g,
     * t_1u and h_g hold 18 pi electrons, the last two are in g_u; PySCF's fractional-occupation RHF has it at +0.0436 Ha, 0.293 Ha
     * above h_g and 0.187 Ha below the next shell). The electrons of g_u can be shared equally by its four members (the
     * average-of-configuration density has the whole group), but no closed-shell determinant occupies the shell whole with this
     * electron count: the full-group target of the singlet is physically impossible and refuses by name, in a few seconds. Until
     * 1.1.1 it refused with a generic status, "last=-8 full-group ROHF symmetry-...", after 107 s on one core: the symmetry-preserving
     * tangent of its 2400 orbital rotations was above a cap of 512, a refusal that came before any physics. The state of the group is
     * multiconfigurational, the GASSCF of the g_u quartet (tests/test_open_shell_c20.c). */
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
    const char *detail = aim_last_error_detail();
    printf("C20 full-group target: %s\n", detail);
    CHECK(wfn == NULL, "the closed-shell singlet of neutral C20 has no determinant of the whole group: the target returned a state");
    CHECK(strstr(detail, "open degenerate shell") != NULL,
          "the refusal is by name, an open degenerate shell of the group, not a generic status");
    CHECK(strstr(detail, "shell of 4 degenerate orbitals") != NULL && strstr(detail, "holds 2 of its 8 spin orbitals") != NULL,
          "the refusal names the four-fold shell that holds two electrons");
    CHECK(strstr(detail, "GASSCF") != NULL, "the refusal names the multiconfigurational state of the group");
    return 0;
}

/* A closed-shell full-group target above the former cap of the symmetry-preserving tangent. Staggered ethane (D3d, 12 operations; C-C
 * 2.89, C-H 2.06 bohr, H-C-C 109.47 degrees) in even-tempered uncontracted s and p shells (each carbon 8 s from 0.1 and 3 p from 0.1,
 * each hydrogen 3 s from 0.05 and 1 p from 0.1, ratio 3: 70 functions, so that 9 occupied times 61 virtual orbitals are 549
 * rotations), a cheap basis whose D3d state is the lowest closed shell: the full-group target returns it, with the energy of the
 * lowest-state route. Until 1.1.1 the tangent was capped at 512 rotations and the target refused every closed shell above it. */
static int large_tangent_ethane(aim_ctx *ctx)
{
    enum { MAX_SHELLS = 64 };
    int32_t center[MAX_SHELLS], angular[MAX_SHELLS], cartesian[MAX_SHELLS], group[MAX_SHELLS], normalized[MAX_SHELLS],
            offsets[MAX_SHELLS + 1];
    double exponent[MAX_SHELLS], coefficient[MAX_SHELLS];
    int n_shells = 0, nao = 0;
    for (int a = 0; a < 8; ++a) {
        const int heavy = a < 2, n_s = heavy ? 8 : 3, n_p = heavy ? 3 : 1;
        const double e_s = heavy ? 0.1 : 0.05, e_p = 0.1;
        for (int l = 0; l < 2; ++l)
            for (int k = 0; k < (l ? n_p : n_s); ++k) {
                center[n_shells] = a;
                angular[n_shells] = l;
                cartesian[n_shells] = 0;
                group[n_shells] = n_shells;
                normalized[n_shells] = 1;
                offsets[n_shells] = n_shells;
                exponent[n_shells] = (l ? e_p : e_s) * pow(3.0, (double)k);
                coefficient[n_shells] = 1.0;
                nao += 2 * l + 1;
                ++n_shells;
            }
    }
    offsets[n_shells] = n_shells;
    const aim_wfn_basis_shells basis = {
        n_shells, n_shells, center, angular, cartesian, group, normalized, offsets, exponent, coefficient
    };
    const double pi = acos(-1.0), r_cc = 2.89, r_ch = 2.06, tetrahedral = 109.4712206 * pi / 180.0;
    const double h_z = 0.5 * r_cc + r_ch * cos(pi - tetrahedral), h_r = r_ch * sin(pi - tetrahedral);
    double z[8] = {6.0, 6.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0}, xyz[24] = {0.0};
    xyz[2] = -0.5 * r_cc;
    xyz[5] = 0.5 * r_cc;
    for (int k = 0; k < 3; ++k) {
        const double a = 2.0 * pi * (double)k / 3.0;
        xyz[3 * (2 + k) + 0] = h_r * cos(a);
        xyz[3 * (2 + k) + 1] = h_r * sin(a);
        xyz[3 * (2 + k) + 2] = -h_z;
        xyz[3 * (5 + k) + 0] = h_r * cos(a + pi / 3.0);
        xyz[3 * (5 + k) + 1] = h_r * sin(a + pi / 3.0);
        xyz[3 * (5 + k) + 2] = h_z;
    }
    const int n_occ = 9, rotations = n_occ * (nao - n_occ);
    printf("ethane, %d shells, %d functions: %d occupied-virtual rotations\n", n_shells, nao, rotations);
    CHECK(rotations > 512, "the tangent of %d rotations is above the former cap of 512", rotations);
    double e_group = NAN, e_lowest = NAN;
    aim_wfn *group_state = aim_wfn_from_geometry_shells_target(
        ctx, 8, z, xyz, 0, 1, AIM_SCF_TARGET_FULL_GROUP, &basis, &e_group);
    if (!group_state) fprintf(stderr, "Full-group target: %s\n", aim_last_error_detail());
    CHECK(group_state != NULL && isfinite(e_group), "the closed-shell ethane target of %d rotations returns its D3d state", rotations);
    CHECK(fabs(aim_wfn_nelec(group_state) - 18.0) < 1e-10, "ethane holds eighteen electrons");
    aim_wfn *lowest_state = aim_wfn_from_geometry_shells_target(
        ctx, 8, z, xyz, 0, 1, AIM_SCF_TARGET_LOWEST, &basis, &e_lowest);
    CHECK(lowest_state != NULL && isfinite(e_lowest), "the lowest-state route of the same basis: %s", aim_last_error_detail());
    printf("  E(full-group target) = %.10f Ha, E(lowest state) = %.10f Ha\n", e_group, e_lowest);
    CHECK(fabs(e_group - e_lowest) < 1e-8, "the D3d state is the lowest closed shell: %.10f against %.10f", e_group, e_lowest);
    /* PySCF 2.15 (RHF in C1, the same exponents as uncontracted normalized primitives, conv_tol 1e-12) */
    CHECK(fabs(e_group - (-78.3644955261)) < 1e-8, "energy %.10f against PySCF -78.3644955261", e_group);
    const char *flag = aim_wfn_scf_flag(group_state);
    CHECK(flag != NULL && strstr(flag, "full-group") != NULL, "the state is flagged as the full-group target that was asked for: %s", flag ? flag : "(none)");
    aim_wfn_destroy(lowest_state);
    aim_wfn_destroy(group_state);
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
    if (!rc && strcmp(which, "large-tangent") == 0) rc |= large_tangent_ethane(ctx);
    if (!rc && strcmp(which, "all") != 0 && strcmp(which, "hydrogen") != 0 &&
        strcmp(which, "h2") != 0 && strcmp(which, "methane") != 0 && strcmp(which, "c20-sto3g") != 0 &&
        strcmp(which, "large-tangent") != 0) {
        fprintf(stderr, "unknown geometry-basis case: %s\n", which);
        rc = 2;
    }
    aim_ctx_destroy(ctx);
    if (!rc) printf("PASS: native geometry HF with named and explicit Gaussian basis data (%s)\n", which);
    return rc;
}
