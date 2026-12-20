/*
 * aim_eto_biot_savart_jet.h — prolate moving-nucleus Biot–Savart geometry jets
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_ETO_BIOT_SAVART_JET_H
#define AIM_ETO_BIOT_SAVART_JET_H

#include "aim_internal.h"

#define AIM_ETO_BS_R_JET_COUNT 3

/* Taylor coefficients of the weighted vector kernel
 *   scale * dV * (r - R_N) / |r - R_N|^3
 * at fixed prolate (u,theta,phi), for R=2a. `nuclear_z_sign` is -1 for
 * nucleus A at z=-a and +1 for nucleus B at z=+a. `dimensionless_measure`
 * contains (cosh(u)^2-cos(theta)^2)sinh(u)sin(theta) and the fixed quadrature
 * weights. Output is [AIM_ETO_BS_R_JET_COUNT][3] in Cartesian component order,
 * with derivatives divided by factorials. The exact scaling is k_0 ~ R,
 * k_1=k_0/R, k_2=0.
 */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_eto_biot_savart_kernel_taylor(
    double R_bohr, double u, double theta, double phi, int32_t nuclear_z_sign,
    double dimensionless_measure, double scale, double kernel_taylor[3][3]);

/* Contract the geometric kernel Taylor coefficients with the real Taylor
 * coefficients of the induced current j_B(R), and return one component of
 * (r-R_N) x j_B including the kernel scale. `direction` is x=0, y=1, z=2.
 */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_eto_biot_savart_contract_taylor(
    int32_t direction, const double kernel_taylor[3][3],
    const double current_taylor[3][3], double integrand_taylor[3]);

#endif
