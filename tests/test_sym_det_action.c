/*
 * test_sym_det_action.c -- exact small-space checks of the matrix-free determinant symmetry action
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_sym_det_action.h"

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
    uint32_t n = 0;
    while (x != 0u) { x &= x - 1u; ++n; }
    return n;
}

static double test_minor_rec(
    const double *U, int32_t n_orb, const int32_t *rows, const int32_t *cols,
    int32_t n_e, int32_t row_index, uint32_t used_cols)
{
    if (row_index == n_e) return 1.0;
    double sum = 0.0;
    for (int32_t j = 0; j < n_e; ++j) {
        const uint32_t bit = UINT32_C(1) << (uint32_t)j;
        if ((used_cols & bit) != 0u) continue;
        const uint32_t higher = used_cols & ~((UINT32_C(1) << (uint32_t)(j + 1)) - UINT32_C(1));
        const double sign = (test_popcount(higher) & 1u) ? -1.0 : 1.0;
        sum += sign * U[(size_t)rows[row_index] * (size_t)n_orb + (size_t)cols[j]] *
               test_minor_rec(U, n_orb, rows, cols, n_e, row_index + 1, used_cols | bit);
    }
    return sum;
}

static double test_minor(const double *U, int32_t n_orb, uint32_t rows_mask, uint32_t cols_mask)
{
    int32_t rows[32], cols[32], nr = 0, nc = 0;
    for (int32_t p = 0; p < n_orb; ++p) {
        const uint32_t bit = UINT32_C(1) << (uint32_t)p;
        if ((rows_mask & bit) != 0u) rows[nr++] = p;
        if ((cols_mask & bit) != 0u) cols[nc++] = p;
    }
    if (nr != nc) return 0.0;
    return test_minor_rec(U, n_orb, rows, cols, nr, 0, 0u);
}

static void test_reference_apply(
    int32_t n_orb, int32_t n_det, const uint32_t *det_a, const uint32_t *det_b,
    const double *U, int32_t n_vec, const double *in, double *out)
{
    for (int32_t root = 0; root < n_vec; ++root) {
        for (int32_t j = 0; j < n_det; ++j) {
            double y = 0.0;
            for (int32_t i = 0; i < n_det; ++i) {
                const double da = test_minor(U, n_orb, det_a[j], det_a[i]);
                const double db = test_minor(U, n_orb, det_b[j], det_b[i]);
                y += da * db * in[(size_t)root * (size_t)n_det + (size_t)i];
            }
            out[(size_t)root * (size_t)n_det + (size_t)j] = y;
        }
    }
}

static void test_make_block_rep(double *U, double theta0, double theta1, int reflect_second)
{
    memset(U, 0, 16u * sizeof(double));
    for (int32_t i = 0; i < 4; ++i) U[(size_t)i * 4u + (size_t)i] = 1.0;
    const double c0 = cos(theta0), s0 = sin(theta0);
    U[0] = c0; U[1] = -s0; U[4] = s0; U[5] = c0;
    const double c1 = cos(theta1), s1 = sin(theta1);
    if (reflect_second) {
        U[10] = c1; U[11] = s1; U[14] = s1; U[15] = -c1;
    } else {
        U[10] = c1; U[11] = -s1; U[14] = s1; U[15] = c1;
    }
}

static void test_transpose4(const double *U, double *Ut)
{
    for (int32_t i = 0; i < 4; ++i)
        for (int32_t j = 0; j < 4; ++j)
            Ut[(size_t)i * 4u + (size_t)j] = U[(size_t)j * 4u + (size_t)i];
}

static void test_product4(const double *A, const double *B, double *AB)
{
    for (int32_t i = 0; i < 4; ++i) {
        for (int32_t j = 0; j < 4; ++j) {
            double x = 0.0;
            for (int32_t k = 0; k < 4; ++k) x += A[(size_t)i * 4u + (size_t)k] * B[(size_t)k * 4u + (size_t)j];
            AB[(size_t)i * 4u + (size_t)j] = x;
        }
    }
}

static int test_exact_action_and_invariants(void)
{
    const int32_t n_orb = 4;
    const int32_t orb_space[4] = {0, 0, 1, 1};
    uint32_t det_a[18], det_b[18];
    int32_t n_det = 0;
    for (uint32_t a = 0; a < 16u; ++a) {
        if (test_popcount(a) != 2u) continue;
        for (uint32_t b = 0; b < 16u; ++b) {
            if (test_popcount(b) != 2u || test_popcount(a & 3u) + test_popcount(b & 3u) != 2u) continue;
            det_a[n_det] = a;
            det_b[n_det] = b;
            ++n_det;
        }
    }
    CHECK(n_det == 18, "GAS fixture has 18 caller-ordered determinants");
    for (int32_t i = 0; i < n_det / 2; ++i) {
        const uint32_t a = det_a[i], b = det_b[i];
        det_a[i] = det_a[n_det - 1 - i]; det_b[i] = det_b[n_det - 1 - i];
        det_a[n_det - 1 - i] = a; det_b[n_det - 1 - i] = b;
    }

    double U[16], U2[16], Ut[16], U12[16];
    test_make_block_rep(U, 0.37, 0.61, 1); /* determinant -1: an improper operation */
    test_make_block_rep(U2, -0.22, 0.44, 0); /* determinant +1 */
    test_transpose4(U, Ut);
    test_product4(U, U2, U12);

    aim_sym_det_action_plan *p = NULL, *pinv = NULL, *p2 = NULL, *p12 = NULL;
    CHECK(aim_sym_det_action_plan_create(n_orb, n_det, det_a, det_b, orb_space, U, 1e-12, &p) == AIM_OK,
          "create improper orthogonal action plan");
    CHECK(aim_sym_det_action_plan_create(n_orb, n_det, det_a, det_b, orb_space, Ut, 1e-12, &pinv) == AIM_OK,
          "create inverse action plan");
    CHECK(aim_sym_det_action_plan_create(n_orb, n_det, det_a, det_b, orb_space, U2, 1e-12, &p2) == AIM_OK,
          "create proper action plan");
    CHECK(aim_sym_det_action_plan_create(n_orb, n_det, det_a, det_b, orb_space, U12, 1e-12, &p12) == AIM_OK,
          "create product action plan");

    const int32_t n_vec = 2;
    double in[36], out[36], ref[36], inv[36], tmp[36], seq[36], product[36];
    for (int32_t i = 0; i < 36; ++i) in[i] = 0.03125 * (double)(i + 1) - 0.2;
    CHECK(aim_sym_det_action_plan_apply(p, n_vec, in, out) == AIM_OK, "apply improper operation to two roots");
    test_reference_apply(n_orb, n_det, det_a, det_b, U, n_vec, in, ref);
    double err = 0.0, norm_in = 0.0, norm_out = 0.0;
    for (int32_t i = 0; i < 36; ++i) {
        err = fmax(err, fabs(out[i] - ref[i]));
        norm_in += in[i] * in[i];
        norm_out += out[i] * out[i];
    }
    CHECK(err < 2e-11, "factored action matches exact signed-minor reference");
    CHECK(fabs(norm_in - norm_out) < 2e-11, "orthogonal action preserves both root norms");

    CHECK(aim_sym_det_action_plan_apply(pinv, n_vec, out, inv) == AIM_OK, "apply exact inverse action");
    for (int32_t i = 0; i < 36; ++i) CHECK(fabs(inv[i] - in[i]) < 3e-11, "inverse restores both root vectors");

    CHECK(aim_sym_det_action_plan_apply(p2, n_vec, in, tmp) == AIM_OK, "apply second operation first");
    CHECK(aim_sym_det_action_plan_apply(p, n_vec, tmp, seq) == AIM_OK, "apply first operation second");
    CHECK(aim_sym_det_action_plan_apply(p12, n_vec, in, product) == AIM_OK, "apply composed orbital representation");
    for (int32_t i = 0; i < 36; ++i)
        CHECK(fabs(seq[i] - product[i]) < 3e-11, "determinant action composes as the orbital representation");

    CHECK(aim_sym_det_action_plan_apply(p, n_vec, in, in) == AIM_OK, "in-place root-major application");
    for (int32_t i = 0; i < 36; ++i)
        CHECK(fabs(in[i] - out[i]) < 2e-12, "in-place result agrees with out-of-place result");

    aim_sym_det_action_plan_destroy(p);
    aim_sym_det_action_plan_destroy(pinv);
    aim_sym_det_action_plan_destroy(p2);
    aim_sym_det_action_plan_destroy(p12);
    return 1;
}

static int test_rejects_leakage_and_missing_partners(void)
{
    const int32_t spaces[4] = {0, 0, 1, 1};
    const uint32_t da[1] = {1u}, db[1] = {0u};
    const int32_t spaces2[2] = {0, 0};
    const uint32_t da2[1] = {1u}, db2[1] = {0u};
    const double angle = 0.4, c = cos(angle), s = sin(angle);
    double cross[16] = {0.0}, rot[4] = {c, -s, s, c}, bad[16] = {0.0};
    for (int32_t i = 0; i < 4; ++i) cross[(size_t)i * 4u + (size_t)i] = 1.0;
    cross[0] = c; cross[3] = -s; cross[12] = s; cross[15] = c;
    for (int32_t i = 0; i < 4; ++i) bad[(size_t)i * 4u + (size_t)i] = 1.0;
    bad[0] = 1.01;

    aim_sym_det_action_plan *p = NULL;
    CHECK(aim_sym_det_action_plan_create(4, 1, da, db, spaces, cross, 1e-12, &p) == AIM_ERR_UNSUPPORTED && p == NULL,
          "reject an orthogonal operation that mixes closed orbital spaces");
    CHECK(aim_sym_det_action_plan_create(4, 1, da, db, spaces, bad, 1e-12, &p) == AIM_ERR_UNSUPPORTED && p == NULL,
          "reject a nonorthogonal orbital matrix");
    CHECK(aim_sym_det_action_plan_create(2, 1, da2, db2, spaces2, rot, 1e-12, &p) == AIM_ERR_UNSUPPORTED && p == NULL,
          "reject a determinant list missing a required GAS partner");
    return 1;
}

int main(void)
{
    if (!test_exact_action_and_invariants()) return 1;
    if (!test_rejects_leakage_and_missing_partners()) return 1;
    puts("PASS: matrix-free actions match signed minors and preserve inverse, norm, composition and GAS closure.");
    return 0;
}
