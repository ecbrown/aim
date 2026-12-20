/*
 * test_eto_kramers_jet.c — analytic degenerate Kramers projector response
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_eto_kramers_jet.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

static int check(int condition, const char *what)
{
    if (condition) return 1;
    fprintf(stderr, "FAIL: %s\n", what);
    return 0;
}

static void matmul4(const double *ar, const double *ai, const double *br, const double *bi,
                    double *cr, double *ci)
{
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) {
            double sr = 0.0, si = 0.0;
            for (int k = 0; k < 4; ++k) {
                const int ik = 4 * i + k, kj = 4 * k + j;
                sr += ar[ik] * br[kj] - ai[ik] * bi[kj];
                si += ar[ik] * bi[kj] + ai[ik] * br[kj];
            }
            cr[4 * i + j] = sr;
            ci[4 * i + j] = si;
        }
    }
}

static void unitary_conjugate4(const double *wr, const double *wi,
                               const double *ar, const double *ai,
                               double *out_re, double *out_im)
{
    double tmp_re[16], tmp_im[16], wdag_re[16], wdag_im[16];
    matmul4(wr, wi, ar, ai, tmp_re, tmp_im);
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) {
            wdag_re[4 * i + j] = wr[4 * j + i];
            wdag_im[4 * i + j] = -wi[4 * j + i];
        }
    }
    matmul4(tmp_re, tmp_im, wdag_re, wdag_im, out_re, out_im);
}

static double max_difference(const double *ar, const double *ai,
                             const double *br, const double *bi, size_t n)
{
    double worst = 0.0;
    for (size_t k = 0; k < n; ++k) {
        const double d = hypot(ar[k] - br[k], ai[k] - bi[k]);
        if (d > worst) worst = d;
    }
    return worst;
}

int main(void)
{
    enum { N = 4, N2 = N * N, JETS = AIM_ETO_KRAMERS_JET_COUNT };
    int ok = 1;
    double h_re[JETS * N2], h_im[JETS * N2];
    double p_re[JETS * N2], p_im[JETS * N2];
    memset(h_re, 0, sizeof(h_re));
    memset(h_im, 0, sizeof(h_im));
    memset(p_re, 0, sizeof(p_re));

    const int32_t i00 = aim_eto_kramers_jet_index(0, 0);
    const int32_t i10 = aim_eto_kramers_jet_index(1, 0);
    const int32_t i01 = aim_eto_kramers_jet_index(0, 1);
    const int32_t i20 = aim_eto_kramers_jet_index(2, 0);
    const int32_t i11 = aim_eto_kramers_jet_index(1, 1);
    const int32_t i21 = aim_eto_kramers_jet_index(2, 1);
    ok &= check(i00 == 0 && i10 == 1 && i01 == 2 && i20 == 3 && i11 == 4 && i21 == 5,
                "mixed R/B coefficient index order is stable");
    ok &= check(aim_eto_kramers_jet_index(3, 1) < 0, "index helper refuses orders above R2B");
    if (!ok) return 1;

    const int occupied[2] = {0, 1};
    const int virtuals[2] = {2, 3};
    const double gap[2] = {3.0, 5.0};
    const double slope_r[2] = {0.4, -0.25};
    const double slope_b[2] = {0.7, 0.3};
    for (int q = 0; q < 2; ++q) {
        const int o = occupied[q], v = virtuals[q];
        const int oo = N * o + o, vv = N * v + v;
        const int ov = N * o + v, vo = N * v + o;
        h_re[(size_t)i00 * N2 + (size_t)vv] = gap[q];
        h_re[(size_t)i10 * N2 + (size_t)ov] = h_re[(size_t)i10 * N2 + (size_t)vo] =
            -gap[q] * slope_r[q];
        h_re[(size_t)i01 * N2 + (size_t)ov] = h_re[(size_t)i01 * N2 + (size_t)vo] =
            -gap[q] * slope_b[q];
        h_re[(size_t)i20 * N2 + (size_t)oo] = gap[q] * slope_r[q] * slope_r[q];
        h_re[(size_t)i20 * N2 + (size_t)vv] = -gap[q] * slope_r[q] * slope_r[q];
        h_re[(size_t)i11 * N2 + (size_t)oo] = 2.0 * gap[q] * slope_r[q] * slope_b[q];
        h_re[(size_t)i11 * N2 + (size_t)vv] = -2.0 * gap[q] * slope_r[q] * slope_b[q];
        h_re[(size_t)i21 * N2 + (size_t)ov] = h_re[(size_t)i21 * N2 + (size_t)vo] =
            2.0 * gap[q] * slope_r[q] * slope_r[q] * slope_b[q];
    }

    int32_t rc = aim_eto_kramers_projector_jet(N, h_re, h_im, 1e-11, 1e-12, p_re, p_im);
    ok &= check(rc == AIM_OK, "isolated analytic Kramers pair accepts its projector jet");
    if (rc == AIM_OK) {
        for (int q = 0; q < 2; ++q) {
            const int o = occupied[q], v = virtuals[q];
            const int oo = N * o + o, vv = N * v + v;
            const int ov = N * o + v, vo = N * v + o;
            const double a = slope_r[q], b = slope_b[q];
            ok &= check(fabs(p_re[(size_t)i00 * N2 + (size_t)oo] - 1.0) < 2e-12 &&
                        fabs(p_re[(size_t)i00 * N2 + (size_t)vv]) < 2e-12,
                        "zero-order projector contains the complete Kramers pair");
            ok &= check(fabs(p_re[(size_t)i10 * N2 + (size_t)ov] - a) < 2e-11 &&
                        fabs(p_re[(size_t)i01 * N2 + (size_t)ov] - b) < 2e-11,
                        "first R and B projector responses match exact rotations");
            ok &= check(fabs(p_re[(size_t)i20 * N2 + (size_t)oo] + a * a) < 2e-11 &&
                        fabs(p_re[(size_t)i11 * N2 + (size_t)oo] + 2.0 * a * b) < 2e-11,
                        "second and mixed projector coefficients preserve subspace normalization");
            ok &= check(fabs(p_re[(size_t)i21 * N2 + (size_t)ov] + 2.0 * a * a * b) < 3e-11 &&
                        fabs(p_re[(size_t)i21 * N2 + (size_t)vo] + 2.0 * a * a * b) < 3e-11,
                        "Taylor RRB projector coefficient matches exact two-state rotation");
        }
    }

    /* A complex constant U(2) change of basis within the degenerate pair
     * changes every matrix representation covariantly, with no branch labels. */
    double w_re[16] = {0}, w_im[16] = {0};
    const double c = cos(0.37), s = sin(0.37);
    w_re[0] = w_re[5] = c;
    w_im[1] = w_im[4] = s;
    w_re[10] = w_re[15] = 1.0;
    double hc_re[JETS * N2], hc_im[JETS * N2];
    double pc_expect_re[JETS * N2], pc_expect_im[JETS * N2];
    double pc_re[JETS * N2], pc_im[JETS * N2];
    for (int32_t slot = 0; slot < JETS; ++slot) {
        unitary_conjugate4(w_re, w_im, h_re + (size_t)slot * N2, h_im + (size_t)slot * N2,
                           hc_re + (size_t)slot * N2, hc_im + (size_t)slot * N2);
        unitary_conjugate4(w_re, w_im, p_re + (size_t)slot * N2, p_im + (size_t)slot * N2,
                           pc_expect_re + (size_t)slot * N2, pc_expect_im + (size_t)slot * N2);
    }
    rc = aim_eto_kramers_projector_jet(N, hc_re, hc_im, 1e-11, 1e-12, pc_re, pc_im);
    ok &= check(rc == AIM_OK, "complex unitary rotation of the Kramers gauge is accepted");
    if (rc == AIM_OK) {
        ok &= check(max_difference(pc_re, pc_im, pc_expect_re, pc_expect_im, JETS * N2) < 2e-9,
                    "all projector jets are covariant under a complex U(2) basis rotation");
    }

    double bad_re[JETS * N2], bad_im[JETS * N2], sentinel_re[JETS * N2], sentinel_im[JETS * N2];
    memcpy(bad_re, h_re, sizeof(h_re));
    memcpy(bad_im, h_im, sizeof(h_im));
    bad_re[(size_t)i00 * N2 + N + 1] = 1e-4;
    for (size_t k = 0; k < JETS * N2; ++k) sentinel_re[k] = sentinel_im[k] = 9.0;
    rc = aim_eto_kramers_projector_jet(N, bad_re, bad_im, 1e-11, 1e-12,
                                       sentinel_re, sentinel_im);
    ok &= check(rc == AIM_ERR_PRECISION, "a split zero-field pair is refused");
    ok &= check(sentinel_re[0] == 9.0 && sentinel_im[0] == 9.0,
                "failed response leaves both output buffers untouched");

    memcpy(bad_re, h_re, sizeof(h_re));
    bad_re[(size_t)i00 * N2 + 2 * N + 2] = 1e-12;
    rc = aim_eto_kramers_projector_jet(N, bad_re, bad_im, 1e-11, 1e-9,
                                       sentinel_re, sentinel_im);
    ok &= check(rc == AIM_ERR_PRECISION, "an unresolved external spectral gap is refused");
    return ok ? 0 : 1;
}
