/*
 * aim_eto_biot_savart_jet.c — prolate moving-nucleus Biot–Savart geometry jets
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_eto_biot_savart_jet.h"

#include <float.h>
#include <math.h>
#include <stddef.h>

int32_t aim_eto_biot_savart_kernel_taylor(
    double R_bohr, double u, double theta, double phi, int32_t nuclear_z_sign,
    double dimensionless_measure, double scale, double kernel_taylor[3][3])
{
    if (!kernel_taylor || (nuclear_z_sign != -1 && nuclear_z_sign != 1) ||
        !isfinite(R_bohr) || !isfinite(u) || !isfinite(theta) || !isfinite(phi) ||
        !isfinite(dimensionless_measure) || !isfinite(scale)) return AIM_ERR_ARG;
    if (!(R_bohr > 0.0) || u < 0.0 || theta < 0.0 || theta > AIM_PI || dimensionless_measure < 0.0)
        return AIM_ERR_RANGE;

    const double cu = cosh(u), su = sinh(u);
    const double ct = cos(theta), st = sin(theta);
    const double radial_shape = cu - (double)nuclear_z_sign * ct;
    const double radial_cube = radial_shape * radial_shape * radial_shape;
    if (!(radial_shape > 0.0) || !(radial_cube > DBL_MIN) || !isfinite(radial_cube)) return AIM_ERR_RANGE;
    const double shape[3] = {
        su * st * cos(phi),
        su * st * sin(phi),
        cu * ct - (double)nuclear_z_sign
    };
    const double factor = scale * dimensionless_measure / radial_cube;
    const double a = 0.5 * R_bohr;
    double result[3][3] = {{0.0}};
    for (int32_t k = 0; k < 3; ++k) {
        result[0][k] = factor * a * shape[k];
        result[1][k] = 0.5 * factor * shape[k];
    }
    for (int32_t r = 0; r < 3; ++r) {
        for (int32_t k = 0; k < 3; ++k) {
            if (!isfinite(result[r][k])) return AIM_ERR_RANGE;
        }
    }
    for (int32_t r = 0; r < 3; ++r)
        for (int32_t k = 0; k < 3; ++k)
            kernel_taylor[r][k] = result[r][k];
    return AIM_OK;
}

static double aim_eto_biot_savart_cross_component(
    int32_t direction, const double r[3], const double j[3])
{
    if (direction == 0) return r[1] * j[2] - r[2] * j[1];
    if (direction == 1) return r[2] * j[0] - r[0] * j[2];
    return r[0] * j[1] - r[1] * j[0];
}

int32_t aim_eto_biot_savart_contract_taylor(
    int32_t direction, const double kernel_taylor[3][3],
    const double current_taylor[3][3], double integrand_taylor[3])
{
    if (direction < 0 || direction > 2 || !kernel_taylor || !current_taylor || !integrand_taylor)
        return AIM_ERR_ARG;
    for (int32_t r = 0; r < 3; ++r) {
        for (int32_t k = 0; k < 3; ++k) {
            if (!isfinite(kernel_taylor[r][k]) || !isfinite(current_taylor[r][k])) return AIM_ERR_RANGE;
        }
    }
    double result[3] = {0.0, 0.0, 0.0};
    for (int32_t total = 0; total < 3; ++total) {
        for (int32_t kr = 0; kr <= total; ++kr) {
            const int32_t jr = total - kr;
            result[total] += aim_eto_biot_savart_cross_component(
                direction, kernel_taylor[kr], current_taylor[jr]);
        }
        if (!isfinite(result[total])) return AIM_ERR_RANGE;
    }
    for (int32_t r = 0; r < 3; ++r) integrand_taylor[r] = result[r];
    return AIM_OK;
}
