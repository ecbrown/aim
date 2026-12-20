/*
 * test_eto_kramers_pencil_jet.c — analytic nonlinear Kramers-pair response
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_eto_kramers_pencil_jet.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

#define TEST_N 4
#define TEST_N2 16
#define TEST_PAIR 2
#define TEST_JETS AIM_ETO_KRAMERS_PENCIL_JET_COUNT

static int test_check(int condition, const char *message)
{
    if (!condition) fprintf(stderr, "FAIL: %s\n", message);
    return condition;
}

static int32_t test_slot(int32_t r_order, int32_t b_order)
{
    return aim_eto_kramers_pencil_jet_index(r_order, b_order);
}

static void test_m4_mul(const double *a, const double *b, double *out)
{
    double tmp[TEST_N2] = {0.0};
    for (int32_t i = 0; i < TEST_N; ++i) {
        for (int32_t j = 0; j < TEST_N; ++j) {
            for (int32_t k = 0; k < TEST_N; ++k)
                tmp[i * TEST_N + j] += a[i * TEST_N + k] * b[k * TEST_N + j];
        }
    }
    memcpy(out, tmp, sizeof(tmp));
}

static void test_m2_mul(const double *a, const double *b, double *out)
{
    double tmp[4] = {0.0};
    for (int32_t i = 0; i < TEST_PAIR; ++i) {
        for (int32_t j = 0; j < TEST_PAIR; ++j) {
            for (int32_t k = 0; k < TEST_PAIR; ++k)
                tmp[2 * i + j] += a[2 * i + k] * b[2 * k + j];
        }
    }
    memcpy(out, tmp, sizeof(tmp));
}

static void test_m2_conjugate_rotation(const double *q, const double *a, double *out)
{
    double qt[4] = {q[0], q[2], q[1], q[3]};
    double first[4];
    test_m2_mul(a, q, first);
    test_m2_mul(qt, first, out);
}

static void test_add_scaled(double scale, const double *source, double *target, size_t count)
{
    for (size_t k = 0; k < count; ++k) target[k] += scale * source[k];
}

static int test_close(double got, double expected, double tolerance)
{
    return isfinite(got) && fabs(got - expected) <= tolerance * (1.0 + fabs(expected));
}

int main(void)
{
    int ok = 1;
    const double e0 = 0.37;
    const double beta = 0.19;
    const double alpha = 1.0 + 2.0 * beta * e0;
    const double h0 = e0 + beta * e0 * e0;
    const double gap = 2.3;
    const double seed_scale = 1.7;
    const double angle = 0.43;
    const double q[4] = {cos(angle), -sin(angle), sin(angle), cos(angle)};
    double u[TEST_JETS][TEST_N2] = {{0.0}};
    double k[TEST_N2] = {0.0};
    double k2[TEST_N2] = {0.0};
    double d[TEST_JETS][TEST_N2] = {{0.0}};
    double h[TEST_JETS][TEST_N2] = {{0.0}};

    for (int32_t i = 0; i < TEST_N; ++i) u[0][i * TEST_N + i] = 1.0;
    k[0 * TEST_N + 2] = 0.31;
    k[2 * TEST_N + 0] = -0.31;
    k[1 * TEST_N + 3] = 0.31;
    k[3 * TEST_N + 1] = -0.31;
    test_m4_mul(k, k, k2);
    memcpy(u[1], k, sizeof(k));
    for (size_t x = 0; x < TEST_N2; ++x) u[3][x] = 0.5 * k2[x];

    d[0][0] = d[0][5] = h0;
    d[0][10] = d[0][15] = h0 + gap;
    /* R-only terms are scalar on the Kramers pair. */
    d[1][0] = d[1][5] = 0.14;
    d[3][0] = d[3][5] = -0.027;
    /* Three distinct magnetic matrices give noncommuting pair responses. */
    d[2][0] = 0.21; d[2][1] = d[2][4] = 0.08; d[2][5] = -0.21;
    d[4][0] = -0.13; d[4][1] = d[4][4] = 0.11; d[4][5] = 0.13;
    d[5][0] = 0.055; d[5][1] = d[5][4] = -0.043; d[5][5] = -0.055;

    /* H(R,B)=U(R) D(R,B) U(R)^T through Taylor order R^2 B. */
    for (int32_t target = 0; target < TEST_JETS; ++target) {
        const int32_t rr = (target == 0 || target == 2) ? 0 :
                           ((target == 1 || target == 4) ? 1 : 2);
        const int32_t bb = (target == 2 || target == 4 || target == 5) ? 1 : 0;
        for (int32_t left = 0; left <= rr; ++left) {
            for (int32_t right = 0; right + left <= rr; ++right) {
                const int32_t middle = rr - left - right;
                const int32_t ds = test_slot(middle, bb);
                if (ds < 0) continue;
                double first[TEST_N2], ut[TEST_N2], term[TEST_N2];
                test_m4_mul(u[test_slot(left, 0)], d[ds], first);
                for (int32_t i = 0; i < TEST_N; ++i)
                    for (int32_t j = 0; j < TEST_N; ++j)
                        ut[i * TEST_N + j] = u[test_slot(right, 0)][j * TEST_N + i];
                test_m4_mul(first, ut, term);
                test_add_scaled(1.0, term, h[target], TEST_N2);
            }
        }
    }

    double partial_re[AIM_ETO_KRAMERS_PENCIL_PARTIAL_COUNT * TEST_N2] = {0.0};
    double partial_im[AIM_ETO_KRAMERS_PENCIL_PARTIAL_COUNT * TEST_N2] = {0.0};
    for (int32_t r = 0; r <= 2; ++r) {
        for (int32_t b = 0; b <= 1; ++b) {
            const int32_t hs = test_slot(r, b);
            if (hs < 0) continue;
            const int32_t ps = aim_eto_kramers_pencil_partial_index(r, 0, b);
            if (ps < 0) continue;
            memcpy(partial_re + (size_t)ps * TEST_N2, h[hs], TEST_N2 * sizeof(double));
        }
    }
    const int32_t p0 = aim_eto_kramers_pencil_partial_index(0, 0, 0);
    const int32_t pe = aim_eto_kramers_pencil_partial_index(0, 1, 0);
    const int32_t pee = aim_eto_kramers_pencil_partial_index(0, 2, 0);
    for (int32_t i = 0; i < TEST_N; ++i) {
        partial_re[(size_t)p0 * TEST_N2 + (size_t)i * TEST_N + (size_t)i] -= h0;
        partial_re[(size_t)pe * TEST_N2 + (size_t)i * TEST_N + (size_t)i] = -alpha;
        partial_re[(size_t)pee * TEST_N2 + (size_t)i * TEST_N + (size_t)i] = -beta;
    }

    double seed_re[TEST_N * TEST_PAIR] = {0.0};
    double seed_im[TEST_N * TEST_PAIR] = {0.0};
    for (int32_t i = 0; i < TEST_PAIR; ++i)
        for (int32_t j = 0; j < TEST_PAIR; ++j)
            seed_re[i * TEST_PAIR + j] = seed_scale * q[2 * i + j];
    double frame_re[TEST_JETS * TEST_N * TEST_PAIR];
    double frame_im[TEST_JETS * TEST_N * TEST_PAIR];
    double energy_re[TEST_JETS * 4];
    double energy_im[TEST_JETS * 4];
    int32_t rc = aim_eto_kramers_pencil_jet(TEST_N, partial_re, partial_im,
        seed_re, seed_im, 1e-11, 1e-9,
        frame_re, frame_im, energy_re, energy_im);
    ok &= test_check(rc == AIM_OK, "nonlinear two-state matrix response is accepted");
    if (rc != AIM_OK) return 1;

    /* Independent reference: solve A=alpha X+beta X^2 order-by-order in
     * the rotated Kramers frame, then C=U Q (alpha I+2 beta X)^(-1/2). */
    double x[TEST_JETS][4] = {{0.0}};
    double low_a[TEST_JETS][4] = {{0.0}};
    for (int32_t slot = 1; slot < TEST_JETS; ++slot) {
        double a[4] = {
            d[slot][0], d[slot][1], d[slot][4], d[slot][5]
        };
        test_m2_conjugate_rotation(q, a, low_a[slot]);
        const int32_t rr = (slot == 1 || slot == 4) ? 1 :
                           ((slot == 3 || slot == 5) ? 2 : 0);
        const int32_t bb = (slot == 2 || slot == 4 || slot == 5) ? 1 : 0;
        double quadratic[4] = {0.0};
        for (int32_t left = 1; left < TEST_JETS; ++left) {
            const int32_t lr = (left == 1 || left == 4) ? 1 :
                               ((left == 3 || left == 5) ? 2 : 0);
            const int32_t lb = (left == 2 || left == 4 || left == 5) ? 1 : 0;
            for (int32_t right = 1; right < TEST_JETS; ++right) {
                const int32_t qr = (right == 1 || right == 4) ? 1 :
                                   ((right == 3 || right == 5) ? 2 : 0);
                const int32_t qb = (right == 2 || right == 4 || right == 5) ? 1 : 0;
                if (lr + qr != rr || lb + qb != bb) continue;
                double term[4];
                test_m2_mul(x[left], x[right], term);
                test_add_scaled(1.0, term, quadratic, 4u);
            }
        }
        for (int32_t z = 0; z < 4; ++z)
            x[slot][z] = (low_a[slot][z] - beta * quadratic[z]) / alpha;
    }

    double x_power[4][TEST_JETS][4] = {{{0.0}}};
    x_power[0][0][0] = x_power[0][0][3] = 1.0;
    for (int32_t degree = 1; degree <= 3; ++degree) {
        for (int32_t target = 0; target < TEST_JETS; ++target) {
            const int32_t rr = (target == 0 || target == 2) ? 0 :
                               ((target == 1 || target == 4) ? 1 : 2);
            const int32_t bb = (target == 2 || target == 4 || target == 5) ? 1 : 0;
            for (int32_t rhs = 1; rhs < TEST_JETS; ++rhs) {
                const int32_t qr = (rhs == 1 || rhs == 4) ? 1 :
                                   ((rhs == 3 || rhs == 5) ? 2 : 0);
                const int32_t qb = (rhs == 2 || rhs == 4 || rhs == 5) ? 1 : 0;
                if (qr > rr || qb > bb) continue;
                const int32_t lhs = test_slot(rr - qr, bb - qb);
                if (lhs < 0) continue;
                double term[4];
                test_m2_mul(x_power[degree - 1][lhs], x[rhs], term);
                test_add_scaled(1.0, term, x_power[degree][target], 4u);
            }
        }
    }
    double g[TEST_JETS][4] = {{0.0}};
    const double invsqrt_alpha = 1.0 / sqrt(alpha);
    const double ratio = 2.0 * beta / alpha;
    const double binomial[4] = {1.0, -0.5, 0.375, -0.3125};
    for (int32_t slot = 0; slot < TEST_JETS; ++slot) {
        for (int32_t degree = 0; degree <= 3; ++degree) {
            const double factor = invsqrt_alpha * binomial[degree] * pow(ratio, (double)degree);
            test_add_scaled(factor, x_power[degree][slot], g[slot], 4u);
        }
    }

    double reference_c[TEST_JETS][TEST_N * TEST_PAIR] = {{0.0}};
    for (int32_t target = 0; target < TEST_JETS; ++target) {
        const int32_t rr = (target == 0 || target == 2) ? 0 :
                           ((target == 1 || target == 4) ? 1 : 2);
        const int32_t bb = (target == 2 || target == 4 || target == 5) ? 1 : 0;
        for (int32_t left = 0; left <= rr; ++left) {
            const int32_t right = test_slot(rr - left, bb);
            for (int32_t i = 0; i < TEST_N; ++i) {
                for (int32_t j = 0; j < TEST_PAIR; ++j) {
                    for (int32_t a = 0; a < TEST_PAIR; ++a) {
                        for (int32_t b = 0; b < TEST_PAIR; ++b) {
                            reference_c[target][i * TEST_PAIR + j] +=
                                u[test_slot(left, 0)][i * TEST_N + a] * q[2 * a + b] *
                                g[right][2 * b + j];
                        }
                    }
                }
            }
        }
    }
    for (int32_t slot = 0; slot < TEST_JETS; ++slot) {
        for (int32_t z = 0; z < 4; ++z) {
            ok &= test_check(test_close(energy_re[(size_t)slot * 4u + (size_t)z], x[slot][z], 3e-7),
                             "energy matrix jet matches the independent quadratic pencil series");
            ok &= test_check(fabs(energy_im[(size_t)slot * 4u + (size_t)z]) <= 3e-7,
                             "real model has real Hermitian energy jets");
        }
        for (int32_t z = 0; z < TEST_N * TEST_PAIR; ++z) {
            ok &= test_check(test_close(frame_re[(size_t)slot * TEST_N * TEST_PAIR + (size_t)z],
                                        reference_c[slot][z], 5e-7),
                             "frame jet matches analytic moving-pair and divided-difference normalization");
            ok &= test_check(fabs(frame_im[(size_t)slot * TEST_N * TEST_PAIR + (size_t)z]) <= 5e-7,
                             "real model has real normalized frame jets");
        }
    }

    double bad_p[TEST_JETS * TEST_N2];
    double bad_q[TEST_JETS * TEST_N2];
    memcpy(bad_p, partial_re, sizeof(bad_p));
    memcpy(bad_q, partial_im, sizeof(bad_q));
    const int32_t bad_index = aim_eto_kramers_pencil_partial_index(0, 0, 1);
    bad_p[(size_t)bad_index * TEST_N2 + 2u] = 0.2;
    double untouched_frame[TEST_JETS * TEST_N * TEST_PAIR];
    double untouched_im[TEST_JETS * TEST_N * TEST_PAIR];
    double untouched_energy[TEST_JETS * 4];
    double untouched_energy_im[TEST_JETS * 4];
    for (size_t z = 0; z < TEST_JETS * TEST_N * TEST_PAIR; ++z) {
        untouched_frame[z] = 71.0;
        untouched_im[z] = -19.0;
    }
    for (size_t z = 0; z < TEST_JETS * 4u; ++z) {
        untouched_energy[z] = 23.0;
        untouched_energy_im[z] = -11.0;
    }
    rc = aim_eto_kramers_pencil_jet(TEST_N, bad_p, bad_q, seed_re, seed_im,
        1e-11, 1e-9, untouched_frame, untouched_im, untouched_energy, untouched_energy_im);
    ok &= test_check(rc == AIM_ERR_PRECISION, "non-Hermitian pencil partials are refused");
    ok &= test_check(untouched_frame[0] == 71.0 && untouched_im[0] == -19.0 &&
                     untouched_energy[0] == 23.0 && untouched_energy_im[0] == -11.0,
                     "failed pencil solve leaves all output buffers unchanged");
    if (!ok) return 1;
    puts("nonlinear Kramers pair pencil response jet tests passed");
    return 0;
}
