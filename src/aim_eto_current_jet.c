/*
 * aim_eto_current_jet.c — local Dirac current response Taylor algebra
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_eto_current_jet.h"

#include <math.h>

int32_t aim_eto_gauge_phase_taylor(
    double R_bohr, double u, double theta, double phi, int32_t direction,
    const double gauge_origin_bohr[3], double phase_taylor[3])
{
    if (!gauge_origin_bohr || !phase_taylor || direction < 0 || direction > 2 ||
        !isfinite(R_bohr) || !isfinite(u) || !isfinite(theta) || !isfinite(phi)) return AIM_ERR_ARG;
    if (!(R_bohr > 0.0) || u < 0.0 || theta < 0.0 || theta > AIM_PI) return AIM_ERR_RANGE;
    for (int32_t k = 0; k < 3; ++k) {
        if (!isfinite(gauge_origin_bohr[k])) return AIM_ERR_ARG;
    }
    const double cu = cosh(u), su = sinh(u), ct = cos(theta), st = sin(theta);
    const double rshape[3] = {su * st * cos(phi), su * st * sin(phi), cu * ct};
    double cross = 0.0;
    if (direction == 0)
        cross = gauge_origin_bohr[1] * rshape[2] - gauge_origin_bohr[2] * rshape[1];
    else if (direction == 1)
        cross = gauge_origin_bohr[2] * rshape[0] - gauge_origin_bohr[0] * rshape[2];
    else
        cross = gauge_origin_bohr[0] * rshape[1] - gauge_origin_bohr[1] * rshape[0];
    const double result[3] = {0.25 * R_bohr * cross, 0.25 * cross, 0.0};
    for (int32_t k = 0; k < 3; ++k) {
        if (!isfinite(result[k])) return AIM_ERR_RANGE;
    }
    for (int32_t k = 0; k < 3; ++k) phase_taylor[k] = result[k];
    return AIM_OK;
}

static double aim_eto_current_product_re(double ar, double ai, double br, double bi)
{
    return ar * br + ai * bi;
}

static double aim_eto_current_product_im(double ar, double ai, double br, double bi)
{
    return ar * bi - ai * br;
}

int32_t aim_eto_dirac_current_b_jet(
    double current_scale, const aim_eto_complex_spinor_r_jet *large,
    const aim_eto_complex_spinor_r_jet *small,
    const aim_eto_complex_spinor_r_jet *large_b,
    const aim_eto_complex_spinor_r_jet *small_b,
    const double phase_taylor[3], double current_taylor[3][3])
{
    if (!isfinite(current_scale) || !large || !small || !large_b || !small_b ||
        !phase_taylor || !current_taylor) return AIM_ERR_ARG;
    for (int32_t r = 0; r < 3; ++r) {
        if (!isfinite(phase_taylor[r])) return AIM_ERR_RANGE;
        for (int32_t spin = 0; spin < 2; ++spin) {
            if (!isfinite(large->re[r][spin]) || !isfinite(large->im[r][spin]) ||
                !isfinite(small->re[r][spin]) || !isfinite(small->im[r][spin]) ||
                !isfinite(large_b->re[r][spin]) || !isfinite(large_b->im[r][spin]) ||
                !isfinite(small_b->re[r][spin]) || !isfinite(small_b->im[r][spin])) return AIM_ERR_RANGE;
        }
    }
    aim_eto_complex_spinor_r_jet large_response = *large_b;
    aim_eto_complex_spinor_r_jet small_response = *small_b;
    for (int32_t total = 0; total < 3; ++total) {
        for (int32_t k = 0; k <= total; ++k) {
            const int32_t base_order = total - k;
            for (int32_t spin = 0; spin < 2; ++spin) {
                large_response.re[total][spin] -= phase_taylor[k] * large->im[base_order][spin];
                large_response.im[total][spin] += phase_taylor[k] * large->re[base_order][spin];
                small_response.re[total][spin] -= phase_taylor[k] * small->im[base_order][spin];
                small_response.im[total][spin] += phase_taylor[k] * small->re[base_order][spin];
            }
        }
    }

    double result[3][3] = {{0.0}};
    for (int32_t total = 0; total < 3; ++total) {
        for (int32_t k = 0; k <= total; ++k) {
            const int32_t base_order = total - k;
            const double lbr0 = large_response.re[k][0], lbi0 = large_response.im[k][0];
            const double lbr1 = large_response.re[k][1], lbi1 = large_response.im[k][1];
            const double sbr0 = small_response.re[k][0], sbi0 = small_response.im[k][0];
            const double sbr1 = small_response.re[k][1], sbi1 = small_response.im[k][1];
            const double lr0 = large->re[base_order][0], li0 = large->im[base_order][0];
            const double lr1 = large->re[base_order][1], li1 = large->im[base_order][1];
            const double sr0 = small->re[base_order][0], si0 = small->im[base_order][0];
            const double sr1 = small->re[base_order][1], si1 = small->im[base_order][1];

            const double x = aim_eto_current_product_re(lbr0, lbi0, sr1, si1) +
                             aim_eto_current_product_re(lbr1, lbi1, sr0, si0) +
                             aim_eto_current_product_re(lr0, li0, sbr1, sbi1) +
                             aim_eto_current_product_re(lr1, li1, sbr0, sbi0);
            const double y = aim_eto_current_product_im(lbr0, lbi0, sr1, si1) -
                             aim_eto_current_product_im(lbr1, lbi1, sr0, si0) +
                             aim_eto_current_product_im(lr0, li0, sbr1, sbi1) -
                             aim_eto_current_product_im(lr1, li1, sbr0, sbi0);
            const double z = aim_eto_current_product_re(lbr0, lbi0, sr0, si0) -
                             aim_eto_current_product_re(lbr1, lbi1, sr1, si1) +
                             aim_eto_current_product_re(lr0, li0, sbr0, sbi0) -
                             aim_eto_current_product_re(lr1, li1, sbr1, sbi1);
            result[total][0] += current_scale * x;
            result[total][1] += current_scale * y;
            result[total][2] += current_scale * z;
        }
    }
    for (int32_t r = 0; r < 3; ++r) {
        for (int32_t k = 0; k < 3; ++k) {
            if (!isfinite(result[r][k])) return AIM_ERR_RANGE;
        }
    }
    for (int32_t r = 0; r < 3; ++r)
        for (int32_t k = 0; k < 3; ++k)
            current_taylor[r][k] = result[r][k];
    return AIM_OK;
}
