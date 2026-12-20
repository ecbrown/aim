/*
 * test_sym_double_group.c -- finite double-group closure and its complex spinor representation
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_internal.h"
#include "aim_sym_double_group.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CHECK(c, ...) do { if (!(c)) { fprintf(stderr, "FAIL: " __VA_ARGS__); fputc('\n', stderr); return 1; } } while (0)

static void real3_product(const double A[9], const double B[9], double C[9])
{
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            C[3 * i + j] = 0.0;
            for (int k = 0; k < 3; ++k) C[3 * i + j] += A[3 * i + k] * B[3 * k + j];
        }
}

static void complex4_product(const double ar[16], const double ai[16], const double br[16], const double bi[16],
                             double cr[16], double ci[16])
{
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j) {
            double re = 0.0, im = 0.0;
            for (int k = 0; k < 4; ++k) {
                const size_t ik = (size_t)i * 4u + (size_t)k;
                const size_t kj = (size_t)k * 4u + (size_t)j;
                re += ar[ik] * br[kj] - ai[ik] * bi[kj];
                im += ar[ik] * bi[kj] + ai[ik] * br[kj];
            }
            cr[(size_t)i * 4u + (size_t)j] = re;
            ci[(size_t)i * 4u + (size_t)j] = im;
        }
}

static void complex4_dagger(const double re[16], const double im[16], double dr[16], double di[16])
{
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j) {
            dr[(size_t)i * 4u + (size_t)j] = re[(size_t)j * 4u + (size_t)i];
            di[(size_t)i * 4u + (size_t)j] = -im[(size_t)j * 4u + (size_t)i];
        }
}

static double max_diff(const double *a, const double *b, size_t n)
{
    double out = 0.0;
    for (size_t i = 0; i < n; ++i) out = fmax(out, fabs(a[i] - b[i]));
    return out;
}

static int make_c3v(aim_sym_group *group)
{
    const double h = -0.5, z = sqrt(3.0) / 2.0;
    const double I[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1};
    const double C3[9] = {h, -z, 0, z, h, 0, 0, 0, 1};
    const double S[9] = {1, 0, 0, 0, -1, 0, 0, 0, 1};
    double C3_2[9], C3S[9], C3_2S[9];
    real3_product(C3, C3, C3_2);
    real3_product(C3, S, C3S);
    real3_product(C3_2, S, C3_2S);
    memset(group, 0, sizeof(*group));
    group->n_ops = 6;
    group->geom_tol = 1e-8;
    group->op_tol = 1e-8;
    memcpy(group->schoenflies, "C3v", 4u);
    group->ops = (aim_sym_op *)calloc(6u, sizeof(*group->ops));
    if (!group->ops) return 1;
    const double *R[6] = {I, C3, C3_2, S, C3S, C3_2S};
    for (int k = 0; k < 6; ++k) {
        memcpy(group->ops[k].R, R[k], 9u * sizeof(double));
        group->ops[k].det = k < 3 ? 1.0 : -1.0;
        group->ops[k].is_identity = k == 0;
        group->ops[k].is_mirror = k >= 3;
    }
    return 0;
}

static int test_c2_lift(void)
{
    const double E[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1};
    const double C2[9] = {-1, 0, 0, 0, -1, 0, 0, 0, 1};
    aim_sym_group spatial;
    memset(&spatial, 0, sizeof(spatial));
    spatial.n_ops = 2;
    spatial.ops = (aim_sym_op *)calloc(2u, sizeof(*spatial.ops));
    if (!spatial.ops) return 1;
    memcpy(spatial.ops[0].R, E, sizeof(E));
    memcpy(spatial.ops[1].R, C2, sizeof(C2));
    spatial.ops[0].det = spatial.ops[1].det = 1.0;
    spatial.ops[0].is_identity = 1;
    aim_sym_double_group group;
    const int32_t rc = aim_sym_double_group_build(&spatial, &group);
    if (rc != AIM_OK) { aim_sym_group_free(&spatial); return 1; }
    const int32_t c2 = 2;
    const int ok = group.n_elements == 4 &&
        group.product[(size_t)c2 * (size_t)group.n_elements + (size_t)c2] == group.central_element;
    aim_sym_double_group_destroy(&group);
    aim_sym_group_free(&spatial);
    return ok ? 0 : 1;
}

int main(void)
{
    CHECK(test_c2_lift() == 0, "a twofold rotation does not square to the central -I");
    aim_sym_group spatial;
    CHECK(make_c3v(&spatial) == 0, "allocate C3v operations");
    aim_sym_double_group group;
    CHECK(aim_sym_double_group_build(&spatial, &group) == AIM_OK, "build the C3v double group");
    CHECK(group.n_spatial == 6 && group.n_elements == 12 && group.central_element == 1,
          "C3v double group size or central element is wrong");
    const int32_t n = group.n_elements;
    CHECK(group.product[1] == group.central_element &&
          group.product[(size_t)group.central_element * (size_t)n + (size_t)group.central_element] == 0,
          "the central sign does not square to the identity");
    for (int32_t a = 0; a < n; ++a) {
        CHECK(group.inverse[a] >= 0, "element %d has no inverse", (int)a);
        for (int32_t b = 0; b < n; ++b) {
            const int32_t ab = group.product[(size_t)a * (size_t)n + (size_t)b];
            CHECK(ab >= 0 && ab < n, "the multiplication table is not closed");
            for (int32_t c = 0; c < n; ++c) {
                const int32_t left = group.product[(size_t)ab * (size_t)n + (size_t)c];
                const int32_t bc = group.product[(size_t)b * (size_t)n + (size_t)c];
                const int32_t right = group.product[(size_t)a * (size_t)n + (size_t)bc];
                CHECK(left == right, "the double-group table is not associative at (%d,%d,%d)", (int)a, (int)b, (int)c);
            }
        }
    }

    /* A C3 generator cubed reaches the nontrivial central sheet. A mirror's proper part is a C2 spin rotation, so the
     * complete four-component mirror matrix also squares to the central -I. */
    const int32_t c3 = 2;
    const int32_t c3_sq = group.product[(size_t)c3 * (size_t)n + (size_t)c3];
    CHECK(group.product[(size_t)c3_sq * (size_t)n + (size_t)c3] == group.central_element,
          "a 2pi spin rotation did not produce the central sign");
    const int32_t mirror = 2 * 3;
    CHECK(group.product[(size_t)mirror * (size_t)n + (size_t)mirror] == group.central_element,
          "the mirror's proper C2 spin lift does not square to -I");

    double max_unitary = 0.0, max_rep = 0.0;
    for (int32_t a = 0; a < n; ++a) {
        double ar[16], ai[16], ad[16], aid[16], p[16], pi[16];
        CHECK(aim_sym_double_group_matrix(&group, a, ar, ai) == AIM_OK, "get element matrix");
        complex4_dagger(ar, ai, ad, aid);
        complex4_product(ad, aid, ar, ai, p, pi);
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j) {
                const size_t ij = (size_t)i * 4u + (size_t)j;
                max_unitary = fmax(max_unitary, fabs(p[ij] - (i == j ? 1.0 : 0.0)));
                max_unitary = fmax(max_unitary, fabs(pi[ij]));
            }
        for (int32_t b = 0; b < n; ++b) {
            double br[16], bi[16], qr[16], qi[16], rr[16], ri[16];
            const int32_t ab = group.product[(size_t)a * (size_t)n + (size_t)b];
            CHECK(aim_sym_double_group_matrix(&group, b, br, bi) == AIM_OK &&
                  aim_sym_double_group_matrix(&group, ab, qr, qi) == AIM_OK, "get product matrices");
            complex4_product(ar, ai, br, bi, rr, ri);
            max_rep = fmax(max_rep, max_diff(rr, qr, 16u));
            max_rep = fmax(max_rep, max_diff(ri, qi, 16u));
        }
    }
    CHECK(max_unitary < 1e-13, "4c representation is not unitary: %.3e", max_unitary);
    CHECK(max_rep < 1e-13, "4c matrices do not represent the group table: %.3e", max_rep);

    /* Conjugation by a unitary group matrix preserves a complex Hermitian 1-RDM. */
    double drho[16] = {1.0, 0.2, 0.1, 0.0,
                       0.2, 0.8, 0.0, 0.0,
                       0.1, 0.0, 0.6, 0.15,
                       0.0, 0.0, 0.15, 0.4};
    double irho[16] = {0.0, 0.3, -0.2, 0.0,
                      -0.3, 0.0, 0.0, 0.1,
                       0.2, 0.0, 0.0, -0.25,
                       0.0, -0.1, 0.25, 0.0};
    for (int32_t a = 0; a < n; ++a) {
        double ur[16], ui[16], ud[16], uid[16], tmp[16], itmp[16], rho_out[16], irho_out[16];
        CHECK(aim_sym_double_group_matrix(&group, a, ur, ui) == AIM_OK, "get density transform matrix");
        complex4_dagger(ur, ui, ud, uid);
        complex4_product(ur, ui, drho, irho, tmp, itmp);
        complex4_product(tmp, itmp, ud, uid, rho_out, irho_out);
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j) {
                const size_t ij = (size_t)i * 4u + (size_t)j;
                const size_t ji = (size_t)j * 4u + (size_t)i;
                CHECK(fabs(rho_out[ij] - rho_out[ji]) < 1e-13 && fabs(irho_out[ij] + irho_out[ji]) < 1e-13,
                      "unitary action did not preserve Hermiticity");
            }
    }
    for (int i = 0; i < 4; ++i) {
        const size_t ii = (size_t)i * 4u + (size_t)i;
        CHECK(group.matrix_re[(size_t)group.central_element * 16u + ii] == -1.0 &&
              group.matrix_im[(size_t)group.central_element * 16u + ii] == 0.0, "central element is not -I");
    }
    {
        const int32_t occ3[3] = {0, 1, 2}, occ4[4] = {0, 1, 2, 3};
        double phase_re = 0.0, phase_im = 0.0, det_residual = INFINITY;
        const double *cr = group.matrix_re + (size_t)group.central_element * 16u;
        const double *ci = group.matrix_im + (size_t)group.central_element * 16u;
        CHECK(aim_sym_determinant_action(4, cr, ci, 3, occ3, 1e-13, &phase_re, &phase_im, &det_residual) == AIM_OK &&
              fabs(phase_re + 1.0) < 1e-13 && fabs(phase_im) < 1e-13 && det_residual < 1e-13,
              "the central element does not act by (-1)^N on an odd determinant");
        CHECK(aim_sym_determinant_action(4, cr, ci, 4, occ4, 1e-13, &phase_re, &phase_im, &det_residual) == AIM_OK &&
              fabs(phase_re - 1.0) < 1e-13 && fabs(phase_im) < 1e-13,
              "the central element does not act by (+1) on an even determinant");
    }
    {
        const int32_t occ1[1] = {0};
        double phase_re = 0.0, phase_im = 0.0, det_residual = 0.0;
        const double *mr = group.matrix_re + (size_t)mirror * 16u;
        const double *mi = group.matrix_im + (size_t)mirror * 16u;
        CHECK(aim_sym_determinant_action(4, mr, mi, 1, occ1, 1e-12, &phase_re, &phase_im, &det_residual) ==
                  AIM_ERR_UNSUPPORTED && det_residual > 0.9,
              "a spin-polarized determinant was assigned a phase when the mirror mixes its occupied spinor");
    }

    /* Time reversal is a distinct antiunitary map. Check T^2 = -I and T D* T^-1 = D for every spatial spin action. */
    double tr[16], ti[16], td[16], tid[16], t2r[16], t2i[16];
    CHECK(aim_sym_time_reversal_spinor(tr, ti) == AIM_OK, "make antiunitary time reversal");
    complex4_product(tr, ti, tr, ti, t2r, t2i);
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j) {
            const size_t ij = (size_t)i * 4u + (size_t)j;
            CHECK(fabs(t2r[ij] - (i == j ? -1.0 : 0.0)) < 1e-15 && fabs(t2i[ij]) < 1e-15,
                  "time reversal does not square to -I");
        }
    complex4_dagger(tr, ti, td, tid);
    for (int32_t a = 0; a < n; ++a) {
        double ar[16], ai[16], aci[16], x[16], xi[16], yr[16], yi[16];
        CHECK(aim_sym_double_group_matrix(&group, a, ar, ai) == AIM_OK, "get time-reversal test matrix");
        for (int i = 0; i < 16; ++i) aci[i] = -ai[i];
        complex4_product(tr, ti, ar, aci, x, xi);
        complex4_product(x, xi, td, tid, yr, yi);
        CHECK(max_diff(yr, ar, 16u) < 1e-13 && max_diff(yi, ai, 16u) < 1e-13,
              "time reversal does not commute antiunitarily with element %d", (int)a);
    }

    printf("C3v double group: 12 elements, central sign and C2 lift verified; unitary %.1e, product %.1e, T^2=-I\n",
           max_unitary, max_rep);
    aim_sym_double_group_destroy(&group);
    aim_sym_group_free(&spatial);
    return 0;
}
