/*
 * aim_eto_magnetic_integrand_jet.c — composed Dirac current and moving-kernel jets
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_eto_magnetic_integrand_jet.h"

#include <math.h>

int32_t aim_eto_dirac_magnetic_bs_integrand_jet(
    double R_bohr, double u, double theta, double phi, int32_t nuclear_z_sign,
    double dimensionless_measure, double kernel_scale, int32_t direction,
    double current_scale,
    const aim_eto_complex_spinor_r_jet *large,
    const aim_eto_complex_spinor_r_jet *small,
    const aim_eto_complex_spinor_r_jet *large_b,
    const aim_eto_complex_spinor_r_jet *small_b,
    const double gauge_origin_bohr[3], double integrand_taylor[3])
{
    if (!integrand_taylor || !gauge_origin_bohr || direction < 0 || direction > 2)
        return AIM_ERR_ARG;

    double phase_taylor[3];
    double current_taylor[3][3];
    double kernel_taylor[3][3];
    double result[3];
    int32_t rc = aim_eto_gauge_phase_taylor(
        R_bohr, u, theta, phi, direction, gauge_origin_bohr, phase_taylor);
    if (rc != AIM_OK) return rc;
    rc = aim_eto_dirac_current_b_jet(
        current_scale, large, small, large_b, small_b, phase_taylor, current_taylor);
    if (rc != AIM_OK) return rc;
    rc = aim_eto_biot_savart_kernel_taylor(
        R_bohr, u, theta, phi, nuclear_z_sign,
        dimensionless_measure, kernel_scale, kernel_taylor);
    if (rc != AIM_OK) return rc;
    rc = aim_eto_biot_savart_contract_taylor(
        direction, (const double (*)[3])kernel_taylor,
        (const double (*)[3])current_taylor, result);
    if (rc != AIM_OK) return rc;
    for (int32_t r = 0; r < 3; ++r) {
        if (!isfinite(result[r])) return AIM_ERR_RANGE;
    }
    for (int32_t r = 0; r < 3; ++r) integrand_taylor[r] = result[r];
    return AIM_OK;
}
