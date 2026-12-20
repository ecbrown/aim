/*
 * test_gasscf_spin_projector.c -- exact spin, multiplicity, closure and spatial-commutation controls
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_gasscf_spin_projector.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CHECK(cond, msg) do { \
    if (!(cond)) { \
        fprintf(stderr, "FAIL: %s\n", (msg)); \
        return 0; \
    } \
} while (0)

static uint32_t test_popcount(uint32_t x)
{
    uint32_t n = 0u;
    while (x != 0u) { x &= x - 1u; ++n; }
    return n;
}

static int32_t test_make_strings(int32_t n_orb, int32_t n_elec, uint32_t forbidden_mask, uint32_t *out, int32_t cap)
{
    int32_t n = 0;
    const uint32_t limit = UINT32_C(1) << (uint32_t)n_orb;
    for (uint32_t mask = 0u; mask < limit; ++mask) {
        if ((mask & forbidden_mask) != 0u || (int32_t)test_popcount(mask) != n_elec) continue;
        if (n >= cap) return -1;
        out[n++] = mask;
    }
    return n;
}

static int32_t test_make_determinants(
    int32_t n_orb, int32_t n_alpha, int32_t n_beta, uint32_t forbidden_mask,
    uint32_t *det_a, uint32_t *det_b, int32_t cap)
{
    uint32_t alpha[1024], beta[1024];
    const int32_t na = test_make_strings(n_orb, n_alpha, forbidden_mask, alpha, 1024);
    const int32_t nb = test_make_strings(n_orb, n_beta, forbidden_mask, beta, 1024);
    if (na < 0 || nb < 0) return -1;
    int32_t n = 0;
    for (int32_t i = 0; i < na; ++i) {
        for (int32_t j = 0; j < nb; ++j) {
            if (n >= cap) return -1;
            det_a[n] = alpha[i];
            det_b[n] = beta[j];
            ++n;
        }
    }
    return n;
}

static int32_t test_det_index(int32_t n_det, const uint32_t *det_a, const uint32_t *det_b, uint32_t a, uint32_t b)
{
    for (int32_t i = 0; i < n_det; ++i) if (det_a[i] == a && det_b[i] == b) return i;
    return -1;
}

static double test_dot(int32_t n, const double *a, const double *b)
{
    double value = 0.0;
    for (int32_t i = 0; i < n; ++i) value += a[i] * b[i];
    return value;
}

static double test_max_abs(int32_t n, const double *a, const double *b)
{
    double err = 0.0;
    for (int32_t i = 0; i < n; ++i) {
        const double d = fabs(a[i] - b[i]);
        if (d > err) err = d;
    }
    return err;
}

static int test_spin_one_half_controls(void)
{
    uint32_t det_a[4], det_b[4];
    const int32_t n_det = test_make_determinants(2, 1, 1, 0u, det_a, det_b, 4);
    CHECK(n_det == 4, "two-orbital singlet/triplet determinant fixture");
    aim_gas_spin_projector *singlet = NULL, *triplet = NULL;
    CHECK(aim_gas_spin_projector_create(2, n_det, det_a, det_b, 1, 1, 0, 1e-11, &singlet) == AIM_OK,
          "create exact singlet projector");
    CHECK(aim_gas_spin_projector_create(2, n_det, det_a, det_b, 1, 1, 2, 1e-11, &triplet) == AIM_OK,
          "create exact triplet projector");
    CHECK(aim_gas_spin_projector_rank(singlet) == 3, "two-orbital singlet multiplicity is three");
    CHECK(aim_gas_spin_projector_rank(triplet) == 1, "two-orbital triplet multiplicity is one");

    const int32_t i_ab = test_det_index(n_det, det_a, det_b, 1u, 2u);
    const int32_t i_ba = test_det_index(n_det, det_a, det_b, 2u, 1u);
    CHECK(i_ab >= 0 && i_ba >= 0, "open-shell determinant indices exist");
    double singlet_vec[4] = {0.0}, triplet_vec[4] = {0.0};
    double singlet_out[4], triplet_out[4], rejected[4];
    singlet_vec[i_ab] = 0.7071067811865475244;
    singlet_vec[i_ba] = 0.7071067811865475244;
    triplet_vec[i_ab] = 0.7071067811865475244;
    triplet_vec[i_ba] = -0.7071067811865475244;
    CHECK(aim_gas_spin_projector_apply(singlet, n_det, 1, singlet_vec, singlet_out) == AIM_OK,
          "project singlet control");
    CHECK(aim_gas_spin_projector_apply(triplet, n_det, 1, triplet_vec, triplet_out) == AIM_OK,
          "project triplet control");
    CHECK(test_max_abs(n_det, singlet_vec, singlet_out) < 2e-10, "known singlet is retained");
    CHECK(test_max_abs(n_det, triplet_vec, triplet_out) < 2e-10, "known triplet is retained");
    CHECK(aim_gas_spin_projector_apply(singlet, n_det, 1, triplet_vec, rejected) == AIM_OK,
          "reject triplet from the singlet sector");
    CHECK(test_dot(n_det, rejected, rejected) < 2e-20, "triplet has no singlet component");
    CHECK(aim_gas_spin_projector_apply(triplet, n_det, 1, singlet_vec, rejected) == AIM_OK,
          "reject singlet from the triplet sector");
    CHECK(test_dot(n_det, rejected, rejected) < 2e-20, "singlet has no triplet component");

    aim_gas_spin_projector_destroy(singlet);
    aim_gas_spin_projector_destroy(triplet);

    aim_gas_spin_projector *invalid = NULL;
    CHECK(aim_gas_spin_projector_create(2, n_det, det_a, det_b, 1, 1, 3, 1e-11, &invalid) == AIM_ERR_UNSUPPORTED &&
          invalid == NULL,
          "reject a forbidden half-integer spin label for two electrons");

    uint32_t det_a_m[9], det_b_m[9];
    const int32_t n_det_m = test_make_determinants(3, 2, 1, 0u, det_a_m, det_b_m, 9);
    CHECK(n_det_m == 9, "fixed-M doublet/quartet determinant fixture");
    aim_gas_spin_projector *doublet = NULL, *quartet = NULL;
    CHECK(aim_gas_spin_projector_create(3, n_det_m, det_a_m, det_b_m, 2, 1, 1, 1e-11, &doublet) == AIM_OK,
          "create S=1/2 projector for unequal spin populations");
    CHECK(aim_gas_spin_projector_create(3, n_det_m, det_a_m, det_b_m, 2, 1, 3, 1e-11, &quartet) == AIM_OK,
          "create S=3/2 projector for unequal spin populations");
    CHECK(aim_gas_spin_projector_rank(doublet) == 8 && aim_gas_spin_projector_rank(quartet) == 1,
          "fixed-M doublet and quartet multiplicities are exact");
    double mixed_m[9], d_out[9], q_out[9], resolved_m[9];
    for (int32_t i = 0; i < n_det_m; ++i) mixed_m[i] = 0.11 * (double)(i + 1) - 0.2;
    CHECK(aim_gas_spin_projector_apply(doublet, n_det_m, 1, mixed_m, d_out) == AIM_OK &&
          aim_gas_spin_projector_apply(quartet, n_det_m, 1, mixed_m, q_out) == AIM_OK,
          "project unequal-spin-population batch");
    for (int32_t i = 0; i < n_det_m; ++i) resolved_m[i] = d_out[i] + q_out[i];
    CHECK(test_max_abs(n_det_m, mixed_m, resolved_m) < 2e-9, "doublet plus quartet resolves fixed-M space");
    aim_gas_spin_projector_destroy(doublet);
    aim_gas_spin_projector_destroy(quartet);
    return 1;
}

static int test_higher_spin_multiplicities_and_resolution(void)
{
    uint32_t det_a[36], det_b[36];
    const int32_t n_det = test_make_determinants(4, 2, 2, 0u, det_a, det_b, 36);
    CHECK(n_det == 36, "four-orbital, four-electron determinant fixture");
    aim_gas_spin_projector *p0 = NULL, *p1 = NULL, *p2 = NULL;
    CHECK(aim_gas_spin_projector_create(4, n_det, det_a, det_b, 2, 2, 0, 1e-11, &p0) == AIM_OK,
          "create S=0 projector");
    CHECK(aim_gas_spin_projector_create(4, n_det, det_a, det_b, 2, 2, 2, 1e-11, &p1) == AIM_OK,
          "create S=1 projector");
    CHECK(aim_gas_spin_projector_create(4, n_det, det_a, det_b, 2, 2, 4, 1e-11, &p2) == AIM_OK,
          "create higher S=2 projector");
    CHECK(aim_gas_spin_projector_rank(p0) == 20, "exact singlet multiplicity over four orbitals");
    CHECK(aim_gas_spin_projector_rank(p1) == 15, "exact triplet multiplicity over four orbitals");
    CHECK(aim_gas_spin_projector_rank(p2) == 1, "exact quintet multiplicity over four orbitals");

    double in[72], v0[72], v1[72], v2[72], twice[72], sum[72];
    for (int32_t i = 0; i < 72; ++i) in[i] = 0.025 * (double)(i + 1) - 0.4;
    CHECK(aim_gas_spin_projector_apply(p0, n_det, 2, in, v0) == AIM_OK, "batch project singlet roots");
    CHECK(aim_gas_spin_projector_apply(p1, n_det, 2, in, v1) == AIM_OK, "batch project triplet roots");
    CHECK(aim_gas_spin_projector_apply(p2, n_det, 2, in, v2) == AIM_OK, "batch project quintet roots");
    for (int32_t i = 0; i < 72; ++i) sum[i] = v0[i] + v1[i] + v2[i];
    CHECK(test_max_abs(72, in, sum) < 2e-9, "all spin sectors resolve the fixed-M determinant space");
    CHECK(fabs(test_dot(n_det, v0, v1) + test_dot(n_det, v0 + n_det, v1 + n_det)) < 2e-9 &&
          fabs(test_dot(n_det, v0, v2) + test_dot(n_det, v0 + n_det, v2 + n_det)) < 2e-9 &&
          fabs(test_dot(n_det, v1, v2) + test_dot(n_det, v1 + n_det, v2 + n_det)) < 2e-9,
          "different total-spin projectors are orthogonal");
    CHECK(aim_gas_spin_projector_apply(p1, n_det, 2, v1, twice) == AIM_OK, "apply triplet projector twice");
    CHECK(test_max_abs(72, v1, twice) < 2e-9, "spin projector is idempotent on a mixed two-root batch");

    aim_gas_spin_projector_destroy(p0);
    aim_gas_spin_projector_destroy(p1);
    aim_gas_spin_projector_destroy(p2);
    return 1;
}

static int32_t test_permutation_sign(uint32_t det, int32_t n_orb, const int32_t *permutation, uint32_t *mapped_out)
{
    int32_t destinations[32], n = 0, sign = 1;
    uint32_t mapped = 0u;
    for (int32_t p = 0; p < n_orb; ++p) {
        if ((det & (UINT32_C(1) << (uint32_t)p)) == 0u) continue;
        const int32_t q = permutation[p];
        destinations[n++] = q;
        mapped |= UINT32_C(1) << (uint32_t)q;
    }
    for (int32_t i = 0; i < n; ++i)
        for (int32_t j = i + 1; j < n; ++j)
            if (destinations[i] > destinations[j]) sign = -sign;
    *mapped_out = mapped;
    return sign;
}

static void test_spatial_permutation_apply(
    int32_t n_orb, int32_t n_det, const uint32_t *det_a, const uint32_t *det_b,
    const int32_t *permutation, int32_t n_vec, const double *in, double *out)
{
    memset(out, 0, (size_t)n_vec * (size_t)n_det * sizeof(double));
    for (int32_t root = 0; root < n_vec; ++root) {
        for (int32_t i = 0; i < n_det; ++i) {
            uint32_t a = 0u, b = 0u;
            const int32_t phase = test_permutation_sign(det_a[i], n_orb, permutation, &a) *
                                  test_permutation_sign(det_b[i], n_orb, permutation, &b);
            const int32_t j = test_det_index(n_det, det_a, det_b, a, b);
            if (j >= 0) {
                out[(size_t)root * (size_t)n_det + (size_t)j] +=
                    (double)phase * in[(size_t)root * (size_t)n_det + (size_t)i];
            }
        }
    }
}

static int test_commutes_with_spatial_sector_projector(void)
{
    uint32_t det_a[36], det_b[36];
    const int32_t n_det = test_make_determinants(4, 2, 2, 0u, det_a, det_b, 36);
    CHECK(n_det == 36, "spatial commutation fixture");
    aim_gas_spin_projector *spin = NULL;
    CHECK(aim_gas_spin_projector_create(4, n_det, det_a, det_b, 2, 2, 2, 1e-11, &spin) == AIM_OK,
          "create spin projector for commutation check");
    const int32_t permutation[4] = {1, 0, 2, 3};
    double in[36], spin_first[36], space_first[36], spatial[36], spin_second[36], space_second[36];
    for (int32_t i = 0; i < 36; ++i) in[i] = sin(0.23 * (double)(i + 1));
    CHECK(aim_gas_spin_projector_apply(spin, n_det, 1, in, spin_first) == AIM_OK,
          "spin projection before spatial projection");
    test_spatial_permutation_apply(4, n_det, det_a, det_b, permutation, 1, in, spatial);
    for (int32_t i = 0; i < n_det; ++i) space_first[i] = 0.5 * (in[i] + spatial[i]);
    CHECK(aim_gas_spin_projector_apply(spin, n_det, 1, space_first, spin_second) == AIM_OK,
          "spin projection after spatial projection");
    test_spatial_permutation_apply(4, n_det, det_a, det_b, permutation, 1, spin_first, spatial);
    for (int32_t i = 0; i < n_det; ++i) space_second[i] = 0.5 * (spin_first[i] + spatial[i]);
    CHECK(test_max_abs(n_det, spin_second, space_second) < 2e-9, "spin and spatial projectors commute");
    for (int32_t i = 0; i < n_det; ++i) CHECK(isfinite(space_first[i]), "spatial projector output is finite");
    aim_gas_spin_projector_destroy(spin);
    return 1;
}

static int test_gas_closure_and_large_space(void)
{
    const uint32_t open_a[1] = {1u}, open_b[1] = {2u};
    aim_gas_spin_projector *p = NULL;
    CHECK(aim_gas_spin_projector_create(2, 1, open_a, open_b, 1, 1, 0, 1e-11, &p) == AIM_ERR_UNSUPPORTED && p == NULL,
          "refuse a GAS determinant list missing its required spin-exchange partner");

    const uint32_t closed_a[2] = {1u, 2u}, closed_b[2] = {1u, 2u};
    CHECK(aim_gas_spin_projector_create(2, 2, closed_a, closed_b, 1, 1, 2, 1e-11, &p) == AIM_ERR_UNSUPPORTED &&
          p == NULL,
          "refuse a valid spin label whose closed GAS sector has zero multiplicity");

    uint32_t det_a[1024], det_b[1024];
    const uint32_t all = (UINT32_C(1) << 12) - UINT32_C(1);
    int32_t n_det = 0;
    for (uint32_t alpha = 0u; alpha <= all; ++alpha) {
        if (test_popcount(alpha) != 6u) continue;
        det_a[n_det] = alpha;
        det_b[n_det] = all ^ alpha; /* one electron in each of twelve closed one-orbital GAS spaces */
        ++n_det;
    }
    CHECK(n_det == 924, "12-orbital singly occupied GAS fixture stays below the determinant cap");
    aim_gas_spin_projector *low = NULL, *high = NULL;
    CHECK(aim_gas_spin_projector_create(12, n_det, det_a, det_b, 6, 6, 0, 1e-10, &low) == AIM_OK,
          "create low-spin projector in the large GAS basis");
    CHECK(aim_gas_spin_projector_create(12, n_det, det_a, det_b, 6, 6, 12, 1e-10, &high) == AIM_OK,
          "create maximum-spin projector in the large GAS basis");
    CHECK(aim_gas_spin_projector_rank(low) == 132, "large-space S=0 multiplicity is counted exactly");
    CHECK(aim_gas_spin_projector_rank(high) == 1, "large-space S=6 multiplicity is counted exactly");
    double *in = (double *)malloc(2u * (size_t)n_det * sizeof(double));
    double *out = (double *)malloc(2u * (size_t)n_det * sizeof(double));
    double *twice = (double *)malloc(2u * (size_t)n_det * sizeof(double));
    double *upper = (double *)malloc(2u * (size_t)n_det * sizeof(double));
    CHECK(in && out && twice && upper, "allocate two-root large-space test arrays");
    for (int32_t i = 0; i < 2 * n_det; ++i) in[i] = cos(0.017 * (double)(i + 1));
    CHECK(aim_gas_spin_projector_apply(low, n_det, 2, in, out) == AIM_OK, "project two roots into large-space S=0");
    CHECK(aim_gas_spin_projector_apply(low, n_det, 2, out, twice) == AIM_OK, "reapply the large-space S=0 projector");
    CHECK(test_max_abs(2 * n_det, out, twice) < 3e-8, "large-space low-spin projector remains idempotent");
    CHECK(aim_gas_spin_projector_apply(high, n_det, 2, in, upper) == AIM_OK, "project two roots into large-space S=6");
    CHECK(fabs(test_dot(n_det, out, upper)) < 3e-8 &&
          fabs(test_dot(n_det, out + n_det, upper + n_det)) < 3e-8,
          "low- and high-spin root batches are orthogonal");
    free(in); free(out); free(twice); free(upper);
    aim_gas_spin_projector_destroy(low);
    aim_gas_spin_projector_destroy(high);
    return 1;
}

int main(void)
{
    if (!test_spin_one_half_controls()) return 1;
    if (!test_higher_spin_multiplicities_and_resolution()) return 1;
    if (!test_commutes_with_spatial_sector_projector()) return 1;
    if (!test_gas_closure_and_large_space()) return 1;
    puts("PASS: exact spin projectors resolve multiplicities, reject nonclosed GAS bases, "
         "and commute with spatial symmetry.");
    return 0;
}
